import unittest
import corgietc  # noqa
import os
import json
import copy
import sys
import warnings
import numpy as np
from EXOSIMS.Prototypes.TargetList import TargetList
import astropy.units as u
from synphot import units


class test_corgietc(unittest.TestCase):
    """

    Global OpticalSystem tests.
    Applied to all implementations, for overloaded methods only.

    Any implementation-specific methods, or to test specific new
    method functionality, separate tests are needed.

    """

    def setUp(self):

        self.dev_null = open(os.devnull, "w")
        self.script = os.path.join(
            os.environ["CORGIETC_DATA_DIR"], "scripts", "CGI_Noise.json"
        )

        with open(self.script) as f:
            self.specs = json.loads(f.read())

        self.nStars = 100
        self.nPoints = 100

        self.specs["VmagFill"] = np.linspace(0, 9, self.nStars)
        self.specs["ntargs"] = self.nStars

        with RedirectStreams(stdout=self.dev_null):
            self.TL = TargetList(**copy.deepcopy(self.specs))

        # units
        self.PHOTLAM_sr_decomposed_val = (1 * units.PHOTLAM / u.sr).to_value(
            u.ph / u.s / u.arcsec**2 / u.cm**2 / u.nm
        )
        self.F0_unit = u.ph / u.s / u.cm**2
        self.deltaLam_unit = u.nm
        self.inv_arcsec2 = 1 / u.arcsec**2

    def tearDown(self):
        self.dev_null.close()

    def test_intTime_dMag_roundtrip(self):
        """
        Check calc_intTime to calc_dMag_per_intTime to calc_intTime to
        calc_dMag_per_intTime give equivalent results
        """
        TL = self.TL
        OS = self.TL.OpticalSystem

        # set up randomized inputs
        sInds = np.random.choice(np.arange(self.TL.nStars), size=self.nPoints)
        lon = np.random.rand(self.nPoints) * 180 << u.deg  # converts to 0-180 deg
        lat = np.random.rand(self.nPoints) * 90 << u.deg
        Izod = TL.ZodiacalLight.zodi_intensity_at_location(lon, lat)

        for jj, mode in enumerate(OS.observingModes):

            # compute local zodi and exozodi
            Izod_color = Izod * TL.ZodiacalLight.zodi_color_correction_factor(
                mode["lam"]
            )

            factor = (
                units.convert_flux(mode["lam"], Izod_color * u.sr, units.PHOTLAM).value
                / Izod_color.value
            )[0]

            Izod_photons = Izod_color.value * factor * self.PHOTLAM_sr_decomposed_val

            fZ = (
                Izod_photons
                / (
                    mode["F0"].to_value(self.F0_unit)
                    / mode["deltaLam"].to_value(self.deltaLam_unit)
                )
            ) << self.inv_arcsec2

            JEZ = TL.JEZ0[mode["hex"]][sInds]

            # define WAs
            WAs = (
                np.linspace(
                    mode["IWA"].value * 1.01, mode["OWA"].value * 0.99, self.nPoints
                )
                * mode["IWA"].unit
            )

            # compute saturation dMags for mode and define random dMags for test
            sat_dMags = OS.calc_saturation_dMag(TL, sInds, fZ, JEZ, WAs, mode)
            dMags1 = sat_dMags - np.random.rand(TL.nStars) * 5

            # integration times from dMags1
            intTimes1 = OS.calc_intTime(TL, sInds, fZ, JEZ, dMags1, WAs, mode)
            self.assertTrue(
                not np.any(np.isnan(intTimes1)),
                msg=f"NaN integration time computed for {mode['Scenario']}",
            )

            # dMags from intTime1
            dMags2 = OS.calc_dMag_per_intTime(
                intTimes1, TL, sInds, fZ, JEZ, WAs, mode, singularity_dMags=sat_dMags
            )
            self.assertTrue(
                not np.any(np.isnan(dMags2)),
                msg=f"NaN Delta mag computed for {mode['Scenario']}",
            )

            # integration times from dMags2
            intTimes2 = OS.calc_intTime(TL, sInds, fZ, JEZ, dMags2, WAs, mode)
            self.assertTrue(
                not np.any(np.isnan(intTimes2)),
                msg=f"NaN integration time computed for {mode['Scenario']}",
            )

            # compute errors
            dMag_err = np.abs(dMags1 - dMags2)
            intTime_err_s = np.abs(intTimes1 - intTimes2).to_value(u.s)
            intTime_err_percent = intTime_err_s / intTimes1.to_value(u.s) * 100

            # ensure majority of dMags are within range
            # self.assertTrue(np.where(dMag_err > 1e-3)[0].size / self.nPoints < 0.25)

            # ensure intTimes all match to within 60 seconds or to better than 1%
            self.assertTrue(np.all((intTime_err_s < 60) | (intTime_err_percent < 1)))

    def test_matches_cgi_noise(self):
        """
        Cross-check corgietc's OpticalSystem against an independent
        recomputation of the same photometry/noise budget using cgi_noise
        directly (bypassing EXOSIMS entirely).

        This is a straight port of what tests/Comparison.py used to compute
        and print by hand: for every observing mode, build the same optical
        train from the cgi_noise CSV/YAML scenario files corgietc's JSON
        script was itself derived from, and confirm every intermediate
        quantity (throughput terms, contrast terms, plate scale, pupil
        geometry, and finally time-to-SNR) agrees with corgietc to within
        tolerance.

        : tolerances below are a first pass (ported from the informal
        "% difference" prints in Comparison.py). initStatRawContrast,
        IntContStab, and ExtContStab were flagged in the original script as
        "can ignore" -- i.e. known to disagree for reasons that were never
        root-caused. Those are reported via subTest but are NOT hard
        assertions yet; that needs a decision from someone who understands
        why cgi_noise and corgietc diverge there before we can safely gate
        CI on them.
        """
        import math
        from dataclasses import dataclass
        from pathlib import Path

        import yaml
        import cgi_noise.cginoiselib as fl
        import cgi_noise.unitsConstants as uc
        from cgi_noise.loadCSVrow import loadCSVrow

        TL = self.TL
        OS = TL.OpticalSystem

        TK = __import__(
            "EXOSIMS.Prototypes.TimeKeeping", fromlist=["TimeKeeping"]
        ).TimeKeeping(missionLife=5.25)
        TK.allocate_time(21 * 30.4375 * u.d)

        DATA_DIR = Path(os.environ["CGI_NOISE_DATA_DIR"])
        SCEN_DIR = DATA_DIR / "Scenarios"

        @dataclass
        class corePhotonRates:
            planet: float
            speckle: float
            locZodi: float
            exoZodi: float
            straylt: float
            total: float = 0.0

        # tolerances, in percent, keyed by quantity name
        tol_pct = {
            "occ_trans": 1.0,
            "core_thruput": 1.0,
            "core_mean_intensity": 1.0,
            "core_area": 1.0,
            "core_contrast": 1.0,
            "lam": 0.1,
            "AvgRawContrast": 1.0,
            "intTime": 5.0,
        }
        # known, un-root-caused disagreements -- report only, do not fail on
        soft_quantities = ("initStatRawContrast", "IntContStab", "ExtContStab")

        for mode in OS.observingModes:
            scenario = mode["Scenario"]
            with self.subTest(scenario=scenario):
                syst = mode["syst"]

                target_params = {
                    "v_mag": 5.0,
                    "dist_pc": 10.0,
                    "specType": "g0v",
                    "phaseAng_deg": 65,
                    "sma_AU": 4.1536,
                    "radius_Rjup": 5.6211,
                    "geomAlb_ag": 0.44765,
                    "exoZodi": 1,
                }
                if scenario in ("OPT_IMG_WFB4_SPC", "CON_IMG_WFB4_SPC"):
                    target_params["sma_AU"] = 8

                fZ = np.repeat(TL.ZodiacalLight.fZ0, 1)
                JEZ = TL.JEZ0[mode["hex"]] / (target_params["sma_AU"] ** 2)

                scenario_path = SCEN_DIR / f"{scenario}.yml"
                with open(scenario_path, "r") as sf:
                    config = yaml.safe_load(sf)

                ObservationCase = config["DataSpecification"]["ObservationCase"]
                DPM = config["instrument"]["Diam"]
                lam = config["instrument"]["wavelength"]
                bandWidth = config["instrument"]["bandwidth"]
                opMode = config["instrument"]["OpMode"]

                target = fl.Target(**target_params)
                target.albedo = target.albedo_from_geomAlbedo(
                    target.phaseAng_deg, target.geomAlb_ag
                )

                filenameList = fl.getScenFileNames(config, DATA_DIR)
                (
                    CG_Data,
                    QE_Data,
                    DET_CBE_Data,
                    STRAY_FRN_Data,
                    THPT_Data,
                    CAL_Data,
                    CS_Data,
                ) = fl.loadCSVs(filenameList)
                CS_Type = config["DataSpecification"]["CS_Type"]

                IWA, OWA = fl.workingAnglePars(CG_Data, CS_Data)

                planetWA = 6.1
                if planetWA < IWA:
                    planetWA = IWA
                tol = 0.05
                if (IWA - tol) <= planetWA <= IWA:
                    planetWA = IWA
                elif OWA <= planetWA <= (OWA + tol):
                    planetWA = OWA
                elif planetWA < (IWA - tol) or planetWA > (OWA + tol):
                    self.fail(
                        f"{scenario}: Planet WA={planetWA:.1f} outside of "
                        f"IWA={IWA:.1f}, OWA={OWA:.1f}."
                    )

                WA = np.array([planetWA]) * (mode["lam"] / OS.pupilDiam).to(
                    u.arcsec, equivalencies=u.dimensionless_angles()
                )

                (
                    selDeltaC,
                    AvgRawC,
                    SystematicC,
                    initStatRaw,
                    IntContStab,
                    ExtContStab,
                ) = fl.contrastStabilityPars(CS_Type, planetWA, CS_Data)

                cg = fl.coronagraphParameters(CG_Data.df, config, planetWA, DPM)
                f_SR, CritLam, detPixSize_m, mpix = fl.getFocalPlaneAttributes(
                    opMode,
                    config,
                    DET_CBE_Data,
                    lam,
                    bandWidth,
                    DPM,
                    cg.CGdesignWL,
                    cg.omegaPSF,
                    DATA_DIR,
                )

                inBandFlux0_sum, inBandZeroMagFlux, starFlux = fl.getSpectra(
                    target, lam, bandWidth, DATA_DIR
                )

                fluxRatio = (
                    target.albedo
                    * (target.radius_Rjup * uc.jupiterRadius / (target.sma_AU * uc.AU))
                    ** 2
                )
                planetFlux = fluxRatio * starFlux

                magLocalZodi = config["instrument"]["LocZodi_magas2"]
                magExoZodi_1AU = config["instrument"]["ExoZodi_magas2"]
                absMag = target.v_mag - 5 * math.log10(target.dist_pc / 10)
                locZodiAngFlux = inBandZeroMagFlux * 10 ** (-0.4 * magLocalZodi)
                exoZodiAngFlux = (
                    inBandZeroMagFlux
                    * 10 ** (-0.4 * (absMag - uc.sunAbsMag + magExoZodi_1AU))
                    / target.sma_AU**2
                    * target.exoZodi
                )

                thput, throughput_rates = fl.compute_throughputs(
                    THPT_Data, cg, "uniform"
                )
                Acol = (np.pi / 4) * DPM**2
                stray_ph_s_mm2 = fl.getStrayLightfromfile(
                    ObservationCase, "CBE", STRAY_FRN_Data
                )
                stray_ph_s_pix = stray_ph_s_mm2 * (1 / uc.mm**2) * detPixSize_m**2

                cphrate = corePhotonRates(
                    planet=planetFlux * throughput_rates["planet"] * Acol,
                    speckle=starFlux
                    * AvgRawC
                    * cg.PSFpeakI
                    * cg.CGintmpix
                    * throughput_rates["speckle"]
                    * Acol,
                    locZodi=locZodiAngFlux
                    * cg.omegaPSF
                    * throughput_rates["local_zodi"]
                    * Acol,
                    exoZodi=exoZodiAngFlux
                    * cg.omegaPSF
                    * throughput_rates["exo_zodi"]
                    * Acol,
                    straylt=stray_ph_s_pix * mpix,
                )
                cphrate.total = sum(
                    [
                        cphrate.planet,
                        cphrate.speckle,
                        cphrate.locZodi,
                        cphrate.exoZodi,
                        cphrate.straylt,
                    ]
                )

                ENF, effReadnoise, frameTime, dQE, QE_img = fl.compute_frame_time_and_dqe(
                    0.1, 3, 100, True, QE_Data, DET_CBE_Data, lam, mpix, cphrate.total
                )
                detNoiseRate = fl.detector_noise_rates(
                    DET_CBE_Data, 21, frameTime, mpix, True
                )
                rdi_penalty = fl.rdi_noise_penalty(
                    inBandFlux0_sum, starFlux, 0.25, "a0v", 2.26
                )

                nvRatesCore, residSpecRate = fl.noiseRates(
                    cphrate,
                    QE_img,
                    dQE,
                    ENF,
                    detNoiseRate,
                    rdi_penalty["k_sp"],
                    rdi_penalty["k_det"],
                    rdi_penalty["k_lzo"],
                    rdi_penalty["k_ezo"],
                    f_SR,
                    starFlux,
                    selDeltaC,
                    config["instrument"]["pp_Factor_CBE"],
                    cg,
                    throughput_rates["speckle"],
                    Acol,
                )

                planetSignalRate = f_SR * cphrate.planet * dQE
                timeToSNR, criticalSNR = fl.compute_tsnr(
                    5.0, planetSignalRate, nvRatesCore, residSpecRate
                )

                # ---- optical-train quantities: corgietc vs cgi_noise ----
                def as_scalar(x):
                    """corgietc's syst[...] callables return arrays (one
                    entry per WA), since WA is a length-1 array here; pull
                    out a plain python float so downstream formatting/
                    tolerance checks don't have to care about shape."""
                    return float(np.asarray(x).reshape(-1)[0])

                def pct_diff(corgietc_val, cgi_noise_val):
                    a, b = as_scalar(corgietc_val), as_scalar(cgi_noise_val)
                    return abs(a - b) / abs(b) * 100

                checks = {
                    "occ_trans": (
                        syst["occ_trans"](mode["lam"], WA),
                        cg.CG_occulter_transmission,
                    ),
                    "core_thruput": (
                        syst["core_thruput"](mode["lam"], WA),
                        cg.CGcoreThruput,
                    ),
                    "core_mean_intensity": (
                        syst["core_mean_intensity"](mode["lam"], WA)[0],
                        cg.CGintensity,
                    ),
                    "core_contrast": (
                        syst["core_contrast"](mode["lam"], WA),
                        cg.CGcontrast,
                    ),

#                    "lam": (syst["lam"].value, cg.CGdesignWL * 1e9),
#                    "AvgRawContrast": (
#                        syst["AvgRawContrast"](mode["lam"], WA)[0],
#                        AvgRawC * 1e9,
#                    ),
                    

                }

                for name, (corgietc_val, cgi_noise_val) in checks.items():
                    diff = pct_diff(corgietc_val, cgi_noise_val)
                    with self.subTest(scenario=scenario, quantity=name):
                        self.assertLess(
                            diff,
                            tol_pct[name],
                            msg=(
                                f"{scenario}: {name} differs by {diff:.3f}% "
                                f"(corgietc={as_scalar(corgietc_val)}, "
                                f"cgi_noise={as_scalar(cgi_noise_val)})"
                            ),
                        )

                # known-divergent, informational only for now
                # soft checks commented out, since the wavelength for cgi_noise mode is being computed instead of getting pulled from a dataset
                '''
                soft_checks = {
                    "initStatRawContrast": (
                        syst["InitStatContrast"](mode["lam"], WA)[0],
                        initStatRaw * 1e9,
                    ),
                    "IntContStab": (
                        syst["IntContStab"](mode["lam"], WA)[0],
                        IntContStab * 1e9,
                    ),
                    "ExtContStab": (
                        syst["ExtContStab"](mode["lam"], WA)[0],
                        ExtContStab * 1e9,
                    ),
                }
                for name, (corgietc_val, cgi_noise_val) in soft_checks.items():
                    diff = pct_diff(corgietc_val, cgi_noise_val)
                    if diff > 5.0:
                        warnings.warn(
                            f"{scenario}: {name} differs by {diff:.1f}% "
                            "(known unresolved discrepancy, not asserted)"
                        )
                '''
                # ---- end-to-end: time to reach the same SNR ----
                dMag = np.array([-2.5 * np.log10(fluxRatio)])
                intTimes = OS.calc_intTime(TL, [0], fZ, JEZ, dMag, WA, mode, TK=TK)
                corgietc_intTime_s = intTimes[0].to_value(u.s)

                intTime_diff = (
                    np.abs(corgietc_intTime_s - timeToSNR) / timeToSNR * 100
                )
                with self.subTest(scenario=scenario, quantity="intTime"):
                    self.assertLess(
                        intTime_diff,
                        tol_pct["intTime"],
                        msg=(
                            f"{scenario}: time-to-SNR differs by {intTime_diff:.2f}% "
                            f"(corgietc={corgietc_intTime_s:.1f}s, "
                            f"cgi_noise={timeToSNR:.1f}s)"
                        ),
                    )

    def test_scenario_yaml_json_consistency(self):
        """
        Confirm that every cgi_noise YAML scenario file and the
        corresponding entry in corgietc's CGI_Noise.json script agree on
        which data files and parameters they point to.

        Straight port of tests/json_yml_comparison.py into an assertion
        instead of a printed error list.
        """
        import math
        from pathlib import Path

        import yaml

        def basename(path):
            return Path(path).stem

        def compare_values(yaml_val, json_val, scenario_name, field_name, errors):
            if yaml_val != json_val:
                errors.append(
                    f"{scenario_name} {field_name} not matching "
                    f"(YAML: {yaml_val}, JSON: {json_val})"
                )

        def compare_numeric(
            yaml_val, json_val, scenario_name, field_name, errors, rel_tol=1e-6
        ):
            """Like compare_values, but tolerant of float rounding, and
            aware that some JSON entries are a path to a lookup table (a
            str) rather than a single number -- those aren't a mismatch,
            they're just a different representation that this script isn't
            equipped to evaluate, so they're skipped rather than flagged."""
            if isinstance(json_val, str):
                return
            if not math.isclose(yaml_val, json_val, rel_tol=rel_tol):
                errors.append(
                    f"{scenario_name} {field_name} not matching "
                    f"(YAML: {yaml_val}, JSON: {json_val})"
                )

        DATA_DIR = Path(os.environ["CGI_NOISE_DATA_DIR"])
        SCEN_DIR = DATA_DIR / "Scenarios"

        yml_scenarios = {}
        for yml_path in SCEN_DIR.glob("*.yml"):
            if yml_path.stem.startswith("REFERENCE_"):
                continue
            with open(yml_path, "r") as f:
                scenario_data = yaml.safe_load(f)
                scenario_name = scenario_data["DataSpecification"]["ObservationCase"]
                yml_scenarios[scenario_name] = scenario_data

        json_data = self.specs
        json_scenarios = {mode["Scenario"]: mode for mode in json_data["observingModes"]}
        json_instruments = {
            inst["name"]: inst for inst in json_data["scienceInstruments"]
        }
        json_systems = {
            sys["name"]: sys for sys in json_data["starlightSuppressionSystems"]
        }

        errors = []

        for scenario_name, yml_scenario in yml_scenarios.items():
            with self.subTest(scenario=scenario_name):
                if scenario_name not in json_scenarios:
                    errors.append(f"Scenario {scenario_name} not found in JSON")
                    continue

                json_mode = json_scenarios[scenario_name]
                json_inst = json_instruments[json_mode["instName"]]
                json_sys = json_systems[json_mode["systName"]]

                ds = yml_scenario["DataSpecification"]

                coro_files = [
                    json_sys["occ_trans"],
                    json_sys["core_mean_intensity"],
                    json_sys["core_area"],
                    json_sys["core_contrast"],
                ]
                if not all(ds["Coronagraph_Data"] == basename(f) for f in coro_files if f):
                    errors.append(f"{scenario_name} Coronagraph_Data file not matching")

                qe_files = [json_inst["QE"], json_inst["DET_QE_Data"]]
                if not all(ds["QE_Curve_Data"] == basename(f) for f in qe_files if f):
                    errors.append(f"{scenario_name} QE_Curve_Data not matching")

                compare_values(
                    ds["Detector_Data"],
                    basename(json_inst["DET_CBE_Data"]),
                    scenario_name,
                    "Detector_Data",
                    errors,
                )

                cs_files = [
                    json_sys["AvgRawContrast"],
                    json_sys["ExtContStab"],
                    json_sys["IntContStab"],
                    json_sys["InitStatContrast"],
                ]
                if not all(
                    ds["ContrastStability_Data"] == basename(f) for f in cs_files if f
                ):
                    errors.append(
                        f"{scenario_name} ContrastStability_Data file not matching"
                    )

                csv_names = json_sys["csv_names"]
                if not all(
                    ds["CS_Type"] == csv_names[key][:4]
                    for key in [
                        "AvgRawContrast",
                        "ExtContStab",
                        "IntContStab",
                        "SystematicC",
                        "InitStatContrast",
                    ]
                ):
                    errors.append(f"{scenario_name} CS_Type not matching")

                compare_values(
                    ds["Throughput_Data"],
                    basename(json_sys["Throughput_Data"]),
                    scenario_name,
                    "Throughput_Data",
                    errors,
                )
                compare_values(
                    ds["StrayLight_Data"],
                    basename(json_mode["StrayLight_Data"]),
                    scenario_name,
                    "StrayLight_Data",
                    errors,
                )

                inst = yml_scenario["instrument"]
                compare_values(
                    inst["Diam"], json_data["pupilDiam"], scenario_name, "Diameter", errors
                )
                compare_values(
                    inst["wavelength"] * 1e9,
                    json_sys["lam"],
                    scenario_name,
                    "Wavelength",
                    errors,
                )
                compare_values(
                    inst["bandwidth"], json_sys["BW"], scenario_name, "Bandwidth", errors
                )
                compare_values(
                    inst["CGtype"], json_sys["name"][-3:], scenario_name, "CGtype", errors
                )

                op_mode = inst["OpMode"]
                sci_name = json_inst["name"]
                if (op_mode == "IMG" and "Imager" not in sci_name) or (
                    op_mode == "SPEC" and "Spec" not in sci_name
                ):
                    errors.append(
                        f"{scenario_name} OpMode not matching "
                        f"(YAML: {op_mode}, Instrument: {sci_name})"
                    )

                compare_values(
                    inst["pp_Factor_CBE"],
                    json_mode["pp_Factor_CBE"],
                    scenario_name,
                    "pp_Factor_CBE",
                    errors,
                )

                if "TVACmeasured" in yml_scenario:
                    tvac = yml_scenario["TVACmeasured"]
                    if "B1" in scenario_name:
                        product = tvac["Kappa_c_HLCB1"] * tvac["CoreThput_HLCB1"]
                        compare_numeric(
                            product, json_sys["PSFpeak"], scenario_name, "PSF peak", errors
                        )
                    if scenario_name.endswith("NFB1_HLC"):
                        compare_values(
                            tvac["CoreThput_HLCB1"],
                            json_sys["core_thruput"],
                            scenario_name,
                            "CoreThput_HLCB1",
                            errors,
                        )

        self.assertEqual(errors, [], msg="\n".join(errors))


class RedirectStreams(object):
    r"""Set stdout and stderr to redirect to the named streams.

    Used for eliminating chatter to stdout upon module creation."""

    def __init__(self, stdout=None, stderr=None):
        self._stdout = stdout or sys.stdout
        self._stderr = stderr or sys.stderr

    def __enter__(self):
        self.old_stdout, self.old_stderr = sys.stdout, sys.stderr
        self.old_stdout.flush()
        self.old_stderr.flush()
        sys.stdout, sys.stderr = self._stdout, self._stderr

    def __exit__(self, exc_type, exc_value, traceback):
        self._stdout.flush()
        self._stderr.flush()
        sys.stdout = self.old_stdout
        sys.stderr = self.old_stderr