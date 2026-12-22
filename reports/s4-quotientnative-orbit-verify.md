# s4-quotientnative-orbit-verify

- Status: **Verified**
- Wren commit: `36e5d18d3b10c1b03b8117bb1f766bf3e8d38853` (archive sha256 `ce9438a0f80fa4f180e9e111de774f2a61ec7d1581e3f39647a5e781d23897b6`, members 114)
- Brine commit: `546b21d187c37b30a86c412fdf465857d6f64367`
- Oracle commit: `28260102bbf3446f7282944de8a39086ebba2684`
- Advisor: `a0ba0378c4763360be3cfbe5f2af1a10653613ac4f6884e5dc3953dcf938a0a4` session `01a29dbf-124b-76a1-8f10-cb005017ad2c`
- Verifier: `5b5d2095a62d30d58949e629291533595cb49c18da53fb1a77ca3bd30bea1bf1`
- Report JSON: `reports/s4-quotientnative-orbit-verify.json` sha256 `2a0a55b1e030f39980044e6f70a08e19da0ee9dc482b84d200a717bb8c2decc5`
- Wall: `123.88s`; peak RSS `82012 KiB`

## Wren 36e5d18 independent checks

| curve | sym order | orbit count | reps | scaling all u | Burnside | partition | direct 405 | controls |
|---|---:|---:|---:|---|---|---|---|---|
| canonical_p19_r13 | 6 | 29 | 28 | True | 29 | True | True | True |
| larger_p37_r31 | 2 | 481 | 480 | True | 481 | True | True | True |
| larger_p67_r73 | 6 | 889 | 888 | True | 889 | True | True | None |
| larger_p313_r349 | 6 | 20301 | 20300 | True | 20301 | True | True | None |
| p15_p16477_r16693 | 6 | 46442709 | None | True | 46442709 | None | None | None |

- `plane_pairs=0` is literal zero direct ordered-pair evaluator calls; the grid scan visits r^2, expanded members are r^2-1, origin contributes 1, and there are 5*r^2 outer4 channel chains. This is Θ(r^2) work, not sub-r^2.

## 64-bit object-safe F_Q

- independent rP=O: `True`; P/Q on curve: `True`/`True`
- H16/H40 payload hashes: `1e88175317a036a076772ef7a7bbcafb2ce6202c87fb9ec705160007ccdcbaab` / `b01e1886b447e83afb3195effaaf35404b03951dc801a18bd953ffebb5520757`
- H16/H40 independent direct-ball 405 hashes: `a4e10cf04d89db0130c1243e9c2efbbc158025e1232fbb045c2c310224fd953a` / `0ff1709eb6f9a3efb3707a4af78945eea5b2e7dff3b5e4adf92bc5e728d93a21`
- self-consistent independent payload hash: `True` / `True`
- committed report match: `True` / `True`; CLI schema `quotientnative.F_Q.v1`: `True`
- boundary: `{"dtype_for_p": "object", "dual_k_law_controls": true, "k6_indices": [0, 1, 2, 3, 4, 5], "k6_k_law_controls": true, "k6_nonzeros": 48, "k_lift_1_shape": [9, 36], "k_lift_1_types": ["int"], "outer_chain_expected": [9223372037854778802, 9223372037854778801], "outer_chain_values": [9223372037854778802, 9223372037854778801], "p_minus_1_squared_mod_p": 1, "two_p_minus_1_mod_p": 9223372037854778801}`
- scope note: `scope says full 405 recurrence not run; ball64 verifies 64-bit F_Q states H16/H40 (not 405 materialization)` (scope text: `lift-only feasibility (base frames, K6, H16/H40 D=1..8 frame monomials); full 405 object-dtype recurrence not run in this probe`)

## Brine orbit integration

{
  "ball64": {
    "H16": {
      "ambient_zero": true,
      "candidate_json_sha256": "bf3d3221eec9d9ec1bce1e758c6950bc15c37edabc58a987d7ea263ef9f23e1a",
      "counter_subset": {
        "cf_frames_calls": 0,
        "cf_get_tensor_calls": 0,
        "direct81_calls": 0,
        "frame_table_calls": 0,
        "lift_dual_k_law_controls": 1,
        "lift_k6_k_law_controls": 1,
        "object_dtype": 1,
        "object_safe_provider": null,
        "plane_pairs": 0,
        "plane_vmod_wmod_calls": 0,
        "point_table_calls": 0,
        "q_index_used": 0,
        "r2_plane_scan": 0
      },
      "json_present": true,
      "keys_21": {
        "B_zero_ok": false,
        "K_bad_pairs": null,
        "To_symmetric": null,
        "derivative_bad_pairs": null,
        "derivative_pairs_checked": null,
        "eq_ok": false,
        "etale_geometric_points": 9,
        "etale_psi3_squarefree": true,
        "etale_rational_points": 1,
        "etale_x_roots_Fp2": 4,
        "frame_y": null,
        "multi": 0,
        "norm_ok": false,
        "ok": null,
        "rank_To": null,
        "ratio_cols": 0,
        "ratio_groups": 0,
        "shift_ok": [
          true,
          true,
          true
        ],
        "simple": 0,
        "t_hat": null,
        "zeros": 0
      },
      "lift": {
        "class": "QuotientNativeFrameLift",
        "dual_k_law_controls": true,
        "k6_indices": [
          0,
          1,
          2,
          3,
          4,
          5
        ],
        "k6_k_law_controls": true,
        "source": "Wren 870d694 s4_quotientnative_lift.py"
      },
      "outputs_405_len": 405,
      "outputs_405_present": true,
      "outputs_405_sha256": "a4e10cf04d89db0130c1243e9c2efbbc158025e1232fbb045c2c310224fd953a",
      "process": {
        "cpu_system_seconds": 0.05953,
        "cpu_user_seconds": 3.7655149999999997,
        "returncode": 0,
        "ru_maxrss_kib": 117392,
        "timed_out": false,
        "wall_seconds": 3.852439699927345
      },
      "quotient": {
        "W_count": 16,
        "merge_count": 4,
        "payload_sha256": "1e88175317a036a076772ef7a7bbcafb2ce6202c87fb9ec705160007ccdcbaab",
        "payload_width": 2029,
        "state_count": 61
      },
      "resources": {
        "downstream_wall_seconds": 0.060415899963118136,
        "peak_rss_kib": 117392,
        "wall_seconds": 3.269435500027612
      },
      "returncode": 0,
      "scaffold_zero": true,
      "schema_version": 1,
      "stderr_tail": "",
      "t_hat": null,
      "t_hat_P_equals_Q": null,
      "verify": {
        "t_hat_P_equals_Q": false
      }
    },
    "H40": {
      "ambient_zero": true,
      "candidate_json_sha256": "854890b6d3c81e1f1fbb4c129ec534d3ae9b31cb20e0c884cb8fc29eefcefd7d",
      "counter_subset": {
        "cf_frames_calls": 0,
        "cf_get_tensor_calls": 0,
        "direct81_calls": 0,
        "frame_table_calls": 0,
        "lift_dual_k_law_controls": 1,
        "lift_k6_k_law_controls": 1,
        "object_dtype": 1,
        "object_safe_provider": null,
        "plane_pairs": 0,
        "plane_vmod_wmod_calls": 0,
        "point_table_calls": 0,
        "q_index_used": 0,
        "r2_plane_scan": 0
      },
      "json_present": true,
      "keys_21": {
        "B_zero_ok": false,
        "K_bad_pairs": null,
        "To_symmetric": null,
        "derivative_bad_pairs": null,
        "derivative_pairs_checked": null,
        "eq_ok": false,
        "etale_geometric_points": 9,
        "etale_psi3_squarefree": true,
        "etale_rational_points": 1,
        "etale_x_roots_Fp2": 4,
        "frame_y": null,
        "multi": 0,
        "norm_ok": false,
        "ok": null,
        "rank_To": null,
        "ratio_cols": 0,
        "ratio_groups": 0,
        "shift_ok": [
          true,
          true,
          true
        ],
        "simple": 0,
        "t_hat": null,
        "zeros": 0
      },
      "lift": {
        "class": "QuotientNativeFrameLift",
        "dual_k_law_controls": true,
        "k6_indices": [
          0,
          1,
          2,
          3,
          4,
          5
        ],
        "k6_k_law_controls": true,
        "source": "Wren 870d694 s4_quotientnative_lift.py"
      },
      "outputs_405_len": 405,
      "outputs_405_present": true,
      "outputs_405_sha256": "0ff1709eb6f9a3efb3707a4af78945eea5b2e7dff3b5e4adf92bc5e728d93a21",
      "process": {
        "cpu_system_seconds": 0.09335,
        "cpu_user_seconds": 6.485264,
        "returncode": 0,
        "ru_maxrss_kib": 142952,
        "timed_out": false,
        "wall_seconds": 6.621771999984048
      },
      "quotient": {
        "W_count": 16,
        "merge_count": 4,
        "payload_sha256": "b01e1886b447e83afb3195effaaf35404b03951dc801a18bd953ffebb5520757",
        "payload_width": 4537,
        "state_count": 137
      },
      "resources": {
        "downstream_wall_seconds": 0.06424520001746714,
        "peak_rss_kib": 142952,
        "wall_seconds": 6.1199523999821395
      },
      "returncode": 0,
      "scaffold_zero": true,
      "schema_version": 1,
      "stderr_tail": "",
      "t_hat": null,
      "t_hat_P_equals_Q": null,
      "verify": {
        "t_hat_P_equals_Q": false
      }
    }
  },
  "ball64_ok": true,
  "ball64_output_hash_matches_independent": {
    "H16": true,
    "H40": true
  },
  "ball64_payload_hash_matches_wren": {
    "H16": true,
    "H40": true
  },
  "blind_json_present": true,
  "blind_json_sha256": "4d3dfd1e448def69be267f87bf3edeeca082a81fbac8ddbb27da019ccc6e46d0",
  "blind_status": "Full-box exact core Verified; ball component not run",
  "commit": "546b21d187c37b30a86c412fdf465857d6f64367",
  "counter_checks": {
    "p19_h16:full_box": {
      "ambient_zero": true,
      "core_ok": true,
      "honest_grid": {
        "expanded_outer_products": 169,
        "grid_indices_examined": 169,
        "orbit_count": 29,
        "orbit_reps_evaluated": 28,
        "r2_plane_scan": 1,
        "symmetry_member_contributions": 168,
        "symmetry_order": 6
      },
      "negative_controls_ok": true,
      "orbit_matches_wren_independent": true,
      "plane_pairs_zero": true,
      "scaffold_zero": true
    },
    "p313_h40:full_box": {
      "ambient_zero": true,
      "core_ok": true,
      "honest_grid": {
        "expanded_outer_products": 121801,
        "grid_indices_examined": 121801,
        "orbit_count": 20301,
        "orbit_reps_evaluated": 20300,
        "r2_plane_scan": 1,
        "symmetry_member_contributions": 121800,
        "symmetry_order": 6
      },
      "negative_controls_ok": true,
      "orbit_matches_wren_independent": true,
      "plane_pairs_zero": true,
      "scaffold_zero": true
    },
    "p37_h40:full_box": {
      "ambient_zero": true,
      "core_ok": true,
      "honest_grid": {
        "expanded_outer_products": 961,
        "grid_indices_examined": 961,
        "orbit_count": 481,
        "orbit_reps_evaluated": 480,
        "r2_plane_scan": 1,
        "symmetry_member_contributions": 960,
        "symmetry_order": 2
      },
      "negative_controls_ok": true,
      "orbit_matches_wren_independent": true,
      "plane_pairs_zero": true,
      "scaffold_zero": true
    },
    "p67_h40:full_box": {
      "ambient_zero": true,
      "core_ok": true,
      "honest_grid": {
        "expanded_outer_products": 5329,
        "grid_indices_examined": 5329,
        "orbit_count": 889,
        "orbit_reps_evaluated": 888,
        "r2_plane_scan": 1,
        "symmetry_member_contributions": 5328,
        "symmetry_order": 6
      },
      "negative_controls_ok": true,
      "orbit_matches_wren_independent": true,
      "plane_pairs_zero": true,
      "scaffold_zero": true
    }
  },
  "ok": true,
  "process": {
    "cpu_system_seconds": 0.909196,
    "cpu_user_seconds": 27.772275,
    "returncode": 0,
    "ru_maxrss_kib": 168476,
    "timed_out": false,
    "wall_seconds": 29.02234160003718
  },
  "runs": {
    "p19_h16:full_box": {
     

## Advisor preflight

- Prompt `reports/s4_quotientnative_orbit_verify_advisor_prompt.txt` sha256 `8dbe49a6f20127c294c12a32e2e5a17be2612e99f3079b2aef2c00114d65f639`; response `reports/s4_quotientnative_orbit_verify_advisor.txt` sha256 `a0ba0378c4763360be3cfbe5f2af1a10653613ac4f6884e5dc3953dcf938a0a4`.
- Official Astra, provider openai, model gpt-6.3-astra, clean scratch without repository docs.

## Scope

- This report verifies the finite algebraic orbits and 64-bit state-provider path; it makes no sub-r^2, Lp, rho, 100x or 256-bit claim.

## Verdicts and scope notes

- `wren_36e5d18_orbit_group_counts_405_p19_p313`: **Verified**
- `wren_36e5d18_p15_orbit_count`: **Supported (group closure/scaling/Burnside verified; tensor skipped)**
- `wren_36e5d18_object_safe_64bit_ball_F_Q`: **Verified (H16/H40 states + independent direct-ball 405 hashes)**
- `brine_546b21d_fullbox_405_21_DdD_K_Bplane_t_hat`: **Verified**
- `brine_546b21d_plane_pairs_zero_and_scaffold_zero`: **Verified (literal plane_pairs=0; honest r2 scan/outer products remain)**
- `brine_546b21d_object_safe_64bit_ball_H16_H40`: **Verified (payload + outputs_405 hashes match independent direct-lift ball; t_hat None)**
- `B_plane_canonical_representative_vs_4db063b_2826010`: **Refuted (non-unique norm-r representative; mathematical validity and 21 keys verified)**
- `sub_r2_runtime_or_speedup`: **Refuted/not claimed (Theta(r^2) scan + outer products; constant-factor symmetry only)**
- `64bit_full_scalar_or_full_box`: **Blocked (full-box r^2 ~8.5e37; ball H16/H40 exact)**
- `controls_and_negative_controls`: **Verified**
- `formal_results_6_lines`: **Verified**

Wren 36e5d18: independent cf.frames scaling-law scan, group closure/inverses, Burnside count and canonical orbit partition confirm symmetry orders 6/2/6/6/6 and orbit counts 29/481/889/20301/46442709, with p19..p313 full-box 405 value+derivatives exact vs independent direct full_box. p15 tensor was not run (count/group only). Advisor order-24 table was illustrative; actual orders are 6/2/6/6/6, formula 1+(r^2-1)/|G| verified. 64-bit object-safe F_Q H16/H40 states and independent direct-lift ball 405 hashes match exact hashes; full 64-bit scalar/full_box remains Blocked. Brine 546b21d: p19..p313 full_box 405/21/DdD/K/t_hat exact vs frozen 2826010; plane_pairs=0 is literal direct ordered-pair evaluations while r^2 representative scan and expanded-member outer products remain (Theta(r^2), constant-factor symmetry only). All scaffold/direct/ambient counters zero; r2_plane_scan=true is honest. B_plane is mathematically valid but uses a non-canonical norm-r representative vs 4db063b/2826010. Brine 64-bit ball H16/H40 payload and outputs_405 hashes match Wren/independent direct-lift ball; t_hat=None (full scalar pending). No 100x, sub-r^2, Lp, rho, or 256-bit claim.

## Exact command and receipt

- Command: `/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_quotientnative_orbit_verify.py --wren-repo /home/majorplayer/Projects/owf-curve-research-worktrees/wren-keel --brine-repo /home/majorplayer/Projects/owf-curve-research-worktrees/brine-loom --brine-commit 546b21d187c37b30a86c412fdf465857d6f64367 --oracle-root <extracted 2826010 archive> --out-json reports/s4-quotientnative-orbit-verify.json --out-md reports/s4-quotientnative-orbit-verify.md`
- Wren commit `36e5d18d3b10c1b03b8117bb1f766bf3e8d38853`; Brine commit `546b21d187c37b30a86c412fdf465857d6f64367`; oracle `28260102bbf3446f7282944de8a39086ebba2684`.
- Max 64-bit ball child RSS `208964` KiB; parent peak `82012` KiB; wall `123.88s`.
- JSON sha256 `869b38a37b3b984917fb26af32f25b2723d8bd296f350c4c34d3bfcf85a3b64a`.
