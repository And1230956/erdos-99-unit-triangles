SHELL := /bin/sh
JOBS ?= 2
export SOURCE_DATE_EPOCH := 1798564854
export PYTHONOPTIMIZE :=
export PYTHONDONTWRITEBYTECODE := 1
.PHONY: paper integrity coordinates verify audit

paper:
	mkdir -p build/paper
	cd source && latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error -outdir=../build/paper recovery.tex

integrity:
	sha256sum -c SHA256SUMS
	cd source/anc && sha256sum -c SHA256SUMS

coordinates:
	python3 -B source/anc/lean/compare.py

verify:
	mkdir -p build/verify
	cp -R source/anc/check build/verify/
	cd build/verify/check && sh verify.sh "$(JOBS)"

audit:
	mkdir -p build/audit
	cp -R source/anc/check build/audit/
	cd build/audit/check && sh audit/run.sh
