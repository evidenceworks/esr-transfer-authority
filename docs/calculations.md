# Additional calculations

Run from the repository root with the dependencies in `requirements.txt`. Use distinct output directories.

| Experiment | Command |
|---|---|
| Lower shock retention | `python extensions/compare.py . ../retention retention 2 1` |
| Lower retention, fixed national floors | `python extensions/compare.py . ../fixed-floor fixed_floor 3 2` |
| Narrower source precision | `python extensions/compare.py . ../precision precision 4 3` |
| Alternative transfer route | `python extensions/compare.py . ../route route 5 4` |
| Relaxed banking limit | `python extensions/compare.py . ../banking bank 5 4` |
| History-dependent second-window orders | `python extensions/history_orders.py . ../history-orders` |
| Annual LP solutions and duals | `python extensions/lp_dual_certificate.py --root . --out ../duals --lambda-values .3 .41` |
| Single-holder solution and mixed external resource calculation | `python extensions/holder_resources.py --root . --out ../external-and-france` |
| Higher retention | `python extensions/independent_frontier.py --root . --out ../retention50 --lambda-value .5` |
| Precision half-width 0.025 Mt | `python extensions/independent_frontier.py --root . --out ../half-precision --k 5 --precision .025` |
| Central displayed precision | `python extensions/independent_frontier.py --root . --out ../central-precision --k 5 --precision 0` |
| Terminal and dated country-group screens | `python extensions/outer_screen.py . ../terminal-screen --terminal` and `python extensions/outer_screen.py . ../prefix-screen` |
| Joint rounding and Italian WEM paths | `python extensions/precision_and_italy.py --root . --out ../precision-and-italy` |
| Exact group bounds at retention 0.41 (S6) | `python extensions/group_bounds.py . ../group-bounds` |

Quick verifies the stored annual primal and dual certificates at retention 0.30 and 0.41 and the four-holder volume witnesses at precision half-widths 0.025 Mt and zero. These last two witnesses establish feasibility with four holders at the volume minimum; the minimum holder count is undetermined. The independent annual formulation uses the same HiGHS solver family. Alternative optimal allocations may differ; compare objectives, feasibility and accounting constraints.

Core recomputes the exact holder bounds, solves for annual flows at the reported allocations and checks the archived France–Netherlands Farkas multipliers. To repeat the mixed-integer searches and compute the multipliers by phase I, use `python code/run_reproduction.py --exhaustive-holders --output ../exhaustive-results`.

Compare the volume minima in `../precision-and-italy/results.json` with `extensions/precision_and_italy_reference.json` (tolerance 10⁻⁷ Mt). Other optimal allocations may differ. The exact S6 bounds are in `../group-bounds/exact_two_path_cuts.json`; compare them with `extensions/group_bounds_reference.json`.
