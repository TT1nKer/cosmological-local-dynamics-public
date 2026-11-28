"""Score the two frozen forecasts without retuning the cuts."""
import json

from passage_forcing import OUT


def main():
    samples={}
    for pair in ("RomeoJuliet","ThelmaLouise","RomulusRemus"):
        directory=OUT if pair=="RomeoJuliet" else OUT/pair
        item=json.loads((directory/"fire_checks.json").read_text())["results"][1]
        samples[pair]=item
    hold=[r for pair,z in samples.items() if pair!="RomeoJuliet" for r in z["tracks"]]
    all_rows=[dict(pair=pair,**r) for pair,z in samples.items() for r in z["tracks"]]
    def qualifies(r):
        return (r["crossed_at_stored_snapshot"] and r["required_kms"]>10 and
                r["at_plane_or_end_kms"]<=r["required_kms"]-5 and
                (r["max_after_first_250Myr_kms"] or 0.)>=r["required_kms"])
    hits=[r for r in hold if r["crossed_at_stored_snapshot"]]
    examples=[r for r in hits if qualifies(r)]
    matched=[r for r in hold if r["geometry_match"]]
    fast=[r for r in matched if r["B_kms"]>=134.4]
    geometry=[r for r in all_rows if r["geometry_match"]]
    extra=[r for r in geometry if abs(r["observer_distance_kpc"]-855)<=250]
    out=dict(registration="3c979f1",assignments=len(all_rows),
        distinct_halos=len({(r["pair"],r["root"]) for r in all_rows}),
        heldout=dict(assignments=len(hold),encounters=len(hits),
            positive_floor_encounters=sum(r["required_kms"]>0 for r in hits),
            primary_predicted_at_least=1,observed_primary=len(examples),primary_passed=bool(examples),
            geometry_matches=len(matched),secondary_predicted_at_most=1,observed_secondary=len(fast),
            secondary_passed=len(fast)<=1),
        total=dict(geometry_matches=len(geometry),exceeds_134_4=sum(r["B_kms"]>=134.4 for r in geometry),
            exceeds_181_65=sum(r["B_kms"]>=181.65 for r in geometry),
            encounters=sum(r["crossed_at_stored_snapshot"] for r in all_rows),
            geometry_matched_encounters=sum(r["crossed_at_stored_snapshot"] for r in geometry),
            geometry_and_fast_encounters=sum(r["crossed_at_stored_snapshot"] and r["B_kms"]>=134.4 for r in geometry)),
        post_hoc_observer_distance=dict(symmetric_window_kpc=[605,1105],assignment_count=len(extra),
            largest_projected_speed_kms=max(r["B_kms"] for r in extra),
            historical_passages=sum(r["crossed_at_stored_snapshot"] for r in extra)),
        high_speed_geometry_examples=[r for r in geometry if r["B_kms"]>=134.4],
        nontrivial_encounter_examples=[r for r in all_rows if r["crossed_at_stored_snapshot"] and r["required_kms"]>0])
    (OUT/"fire_holdout_scores.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(out["heldout"],out["total"])


if __name__=="__main__":
    main()
