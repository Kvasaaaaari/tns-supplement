# Project instructions

Standalone numerical-linear-algebra monograph (`docs/01..14-*.md` + `docs/appendix-*.md`) reviewing `../imaginary_time_evo/` with Julia scripts in `checks/`.

Run after edits:
```bash
bash checks/run_ci.sh
python3 checks/check_links.py --sync --run-julia <NN>
```
