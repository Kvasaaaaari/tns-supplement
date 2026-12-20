# Project instructions

Standalone TNs supplement (numerical linear algebra behind tensor-network sweep algorithms) in two layers across six namespaced tracks defined in `checks/vault-config.json`: project-agnostic core tracks (`docs/{nla,sym,tn,alg,synthesis}/NN-*.md`) and case modules (`docs/cases/<slug>/NN-*.md`; Case A = `../imaginary_time_evo/`), with track-mirrored Julia scripts in `checks/<dir>/` and captured transcripts in `checks/output/<dir>/`. Case docs may cite core docs; core docs and core checks must not cite cases (Invariant 3, enforced by `checks/check_links.py`). Restructure plan and gate log: `reviews/restructure-plan.md`, `reviews/gate-log.md`.

Run after edits:
```bash
bash checks/run_ci.sh
python3 checks/check_links.py --sync --run-julia <id|track|all>
```
