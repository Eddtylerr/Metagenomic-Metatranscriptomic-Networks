PYTHON ?= python3
RSCRIPT ?= Rscript --vanilla
N ?= 999

.PHONY: verify sensitivity check refit null figures plots networks
verify:
	"$(PYTHON)" scripts/check_paths.py
	"$(PYTHON)" scripts/verify.py
	"$(PYTHON)" scripts/verify_genomes.py

sensitivity: verify
	$(RSCRIPT) scripts/layers.R
	$(RSCRIPT) scripts/mb.R
	$(RSCRIPT) scripts/zeros.R
	"$(PYTHON)" scripts/compare.py export
	"$(PYTHON)" scripts/check_refits.py

check:
	"$(PYTHON)" scripts/check_refits.py

refit:
	$(RSCRIPT) scripts/refit.R

null:
	$(RSCRIPT) scripts/null.R --network-root=data/consensus --out-dir=build/null-$(N) --n-perm=$(N)

figures: plots networks

plots:
	"$(PYTHON)" scripts/work.py
	"$(PYTHON)" scripts/splots.py
	"$(PYTHON)" scripts/draw.py
	"$(PYTHON)" -c "from scripts.verify import table, REF, ROOT; assert list(table(REF/'Figure7_tip_key.tsv'))==list(table(ROOT/'build/figures/Figure7_tip_key.tsv'))"

networks:
	"$(PYTHON)" scripts/render_networks.py
