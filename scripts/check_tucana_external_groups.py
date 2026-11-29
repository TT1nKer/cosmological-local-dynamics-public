"""Present differential acceleration from catalogued groups outside the Local Group."""
import json

import numpy as np

from local_group_neighbors import EQ_TO_GAL, ROOT, unit
from tucana_passage import G, KPC_OVER_KMS_GYR


def projected_field(groups, dwarf, host, sightline):
    centers = np.array([1000 * row["distance_mpc"] * unit(row["l_deg"], row["b_deg"])
                        for row in groups])
    gm = G * np.array([row["mass_msun"] for row in groups])

    def acceleration(position):
        delta = centers - position
        return gm[:, None] * delta / np.linalg.norm(delta, axis=1)[:, None]**3

    contributions = (acceleration(dwarf) - acceleration(host)) @ sightline / KPC_OVER_KMS_GYR
    total = float(contributions.sum())
    drop_one = total - contributions

    def potential(position):
        return -np.sum(gm / np.linalg.norm(centers - position, axis=1))

    def potential_difference(shift):
        return potential(dwarf + shift*sightline) - potential(host + shift*sightline)

    step = 0.1  # kpc, along the fixed sightline, in the two independent potentials
    numerical = -(potential_difference(step) - potential_difference(-step)) / (2*step*KPC_OVER_KMS_GYR)
    if abs(numerical - total) > 1e-6:
        raise ArithmeticError("Force and directional potential derivative disagree")
    names = [row["name"] for row in groups]
    return dict(
        group_count=len(names),
        projected_acceleration_kms_per_gyr=total,
        potential_derivative_check_kms_per_gyr=float(numerical),
        per_group_kms_per_gyr=dict(zip(names, contributions.tolist(), strict=True)),
        omit_one_min=dict(group=names[np.argmin(drop_one)], net_kms_per_gyr=float(min(drop_one))),
        omit_one_max=dict(group=names[np.argmax(drop_one)], net_kms_per_gyr=float(max(drop_one))),
    )


def main():
    directory = ROOT / "results"
    groups = json.loads((directory/"group_flow/neighbors.json").read_text())
    astrometry = json.loads((directory/"tucana_passage/measurements.json").read_text())
    host = astrometry["M31"]
    dwarf = astrometry["galaxies"]["Tucana"]
    n = EQ_TO_GAL @ unit(*host["center_deg"])
    host_position = host["D_kpc"][0] * n
    dwarf_position = dwarf["D_kpc"][0] * (EQ_TO_GAL @ unit(*dwarf["center_deg"]))
    result = dict(
        epoch="Present day",
        sign="Positive accelerates Tucana relative to M31 along the current observer-to-M31 direction.",
        inputs=["results/group_flow/neighbors.json", "results/tucana_passage/measurements.json"],
        assumptions="Nominal group orbital masses treated as point sources. The group catalog and heliocentric dwarf coordinates share an observer origin, neglecting the Sun's offset from the Galactic centre. The two catalogs are alternative assignments of the same external systems.",
        scope="Discrete groups external to the Local Group. Diffuse mass, Local Group members, mass errors and historical evolution would be needed for a full forcing budget.",
        cases={name: projected_field(rows, dwarf_position, host_position, n)
               for name, rows in groups["variants"].items()},
    )
    out = directory/"tucana_forcing/present_external_groups.json"
    out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    for name, case in result["cases"].items():
        print(name, case["projected_acceleration_kms_per_gyr"], case["omit_one_max"])


if __name__ == "__main__":
    main()
