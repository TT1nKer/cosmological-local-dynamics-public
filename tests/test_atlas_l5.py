"""Observational regressions for C/2024 L5, including the failed forecast."""

from pathlib import Path
import json
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results/atlas_l5"
sys.path.insert(0, str(ROOT / "scripts"))


def read(name):
    return json.loads((DATA / name).read_text())


def test_distinct_chronological_samples_and_known_failure():
    lines = (DATA / "positions.mpc").read_text().splitlines()
    assert len(lines) == 1302
    assert all(len(r) == 80 and r[77:80] != "I41" for r in lines)
    assert sum(r[15:19] == "2025" for r in lines) == 833
    assert sum(r[15:19] == "2026" for r in lines) == 219
    assert len({(r[15:25], r[77:80]) for r in lines if r[15:19] == "2026"}) == 70
    f = read("forecasts.json")
    old = f["early_gravity"]
    assert old["train"]["observations"] == 218
    assert all(k[:10] <= "2024-09-04" for k in old["train"]["station_night_offsets_arcsec"])
    later = f["through_2025_gravity"]["hold_2026"]["median_arcsec"]
    assert 1 < old["hold_2026"]["median_arcsec"] / later < 2
    assert read("dynamics.json")["registered_outcomes"]["2026_improved_at_least_twofold"] is False


def test_independent_reference_and_two_sided_force_removal():
    d = read("dynamics.json")
    for key in ("gravity", "outgassing"):
        f = d[key]["flyby"]
        assert f["utc"].startswith("2022-01-24")
        comparison = d[key]["counterfactual"]
        assert comparison["roundtrip_2024_position_km"] < 2
        assert comparison["full_barycentric_energy_km2_s2"] > 0 > comparison["no_saturn_energy_removing_its_monopole_too"]
        assert abs(d[key]["outbound"][-1]["v_excess_km_s"] - d[key]["outbound"][-2]["v_excess_km_s"]) < 1e-4
    assert abs(d["jpl"]["integrated_nominal_km"] - d["jpl"]["jpl_CAD_nominal_km"]) < 500


def test_archived_elements_reproduce_their_measuring_arc():
    for name, v in read("dynamics.json")["archived_forecasts"].items():
        assert v["own_arc"]["median_arcsec"] < 0.5, name
        assert 55 < v["2026"]["median_arcsec"] < 70, name
    w = read("weighting.json")
    assert w["both_years_improve_by_cutoff"] == [False, True, True, True]


def test_camera_reference_frames_and_hyperbolic_conversion():
    pytest.importorskip("jplephem")
    from atlas_l5_orbit import ECLIPTIC, EPOCH, GM, hyperbolic_state
    class AtOrigin:
        @staticmethod
        def direct(code, jd):
            return np.zeros((2, 3))
    state = hyperbolic_state(AtOrigin(), EPOCH, 3.4, 1.04, 0, 0, 0, 0)
    assert state[:3] == pytest.approx([3.4, 0, 0])
    speed = np.sqrt(GM[0] * 2.04 / 3.4)
    assert ECLIPTIC.inv().apply(state[3:]) == pytest.approx([0, speed, 0])


def test_pointing_radii_and_train_only_removal():
    rows = read("pointing.json")["years"]["2026"]
    assert rows["early_robust"]["exposures_inside"][0] == 219
    assert rows["MPEC 2024-R266"]["exposures_inside"][2] == 0
    influence = read("influence.json")
    assert len(influence["random_five"]) == 99
    assert influence["targeted_beats_n_of_99"] == 99
    lines = (DATA / "positions.mpc").read_text().splitlines()
    for r in influence["ranked_train_rows"]:
        row = lines[r["mpc_line"] - 1]
        assert row[77:80] == r["station"] and row[15:25] <= "2024 09 04"
    top = influence["remove_ranked"]["5"]
    assert abs(top["2026"] - 13.35) < 0.02
    assert all(min(t["removed_mpc_lines"]) > 0 and len(set(t["removed_mpc_lines"])) == 5
               for t in influence["random_five"])


def test_outer_tail_and_competing_inner_coma_directions():
    data = read("cobs_tail_test.json")
    assert (data["eligible_reports"], data["eligible_nights"], len(data["observers"])) == (23, 16, 7)
    assert (data["antisolar_within_45"], data["trailing_within_45"]) == (13, 16)
    assert len(data["sunward_projected_half_plane"]) == 3
    assert max(data["jpl_crosscheck_max_deg"].values()) < 0.001
    alt = read("geometry.json")
    assert not alt["registered_pass"]
    assert alt["two_directions"]["full_params"][7] < 1e-5
    assert alt["negative_velocity"]["held_2026"]["median_arcsec"] > 0.75


def test_aperture_sign_and_irsa_status():
    m = read("lco_measurements.json")
    assert m["all"]["n_nights"] == 1 and not m["all"]["passes"]
    assert 0.60 < m["images"][0]["along_arcsec"] < 0.65
    assert len(m["images"][0]["control_star_arcsec"]) >= 3
    assert read("ztf_access.json")["selection_completed"] is False
    pytest.importorskip("astropy")
    pytest.importorskip("jplephem")
    from measure_atlas_l5_images import aperture
    yy, xx = np.mgrid[-12.:13., -12.:13.]
    core = np.exp(-(xx**2 + yy**2)/2)
    eastward_coma = 0.08*np.exp(-((xx-4)**2 + yy**2)/3)
    small = aperture(core + eastward_coma, xx, yy, 2.5)[0]
    large = aperture(core + eastward_coma, xx, yy, 6)[0]
    assert (large-small)[0] > 0.2 and abs((large-small)[1]) < 1e-10


def test_background_stars_do_not_become_outer_tail_detections():
    result = read("baa_tail_test.json")
    assert result["april_within_20_of_99"] is None
    march, _, april = result["images"].values()
    assert march["status"] == "saturated_neighbour"
    assert april["gaia"]["registration_stars"] >= 6
    assert april["gaia"]["registration_rms_px"] < 1
    assert april["status"] == "insufficient_consistent_uncontaminated_annuli"
    inner = april["gaia_mask_annuli"][0]["two_mask_widths"]
    assert all(100 < x["pa_deg"] < 115 for x in inner)
