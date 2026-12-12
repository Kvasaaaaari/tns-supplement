# Project instructions

Standalone numerical-linear-algebra review in two layers: project-agnostic core chapters (`docs/NN-*.md`) and case modules (`docs/Xn-*.md`; Case A = `../imaginary_time_evo/`), with Julia scripts in `checks/` named by the same prefix. Case chapters may cite core chapters; core chapters must not cite cases (lint-enforced from restructure step 5). Restructure plan: `reviews/restructure-plan.md`.

Run after edits:
```bash
bash checks/run_ci.sh
python3 checks/check_links.py --sync --run-julia <NN|Xn>
```
