.PHONY: install pipeline test test-opt verify clean

SOURCE ?= /tmp/ec_repo

install:
	python3 -m pip install -e ".[dev]"

pipeline:
	python3 scripts/15_run_complete_pipeline.py --source $(SOURCE)

test:
	python3 -m pytest -q

test-opt:
	python3 -O -m pytest -q

verify: test test-opt
	python3 scripts/14_verify_integrity.py

clean:
	rm -rf databases/build/*.sqlite databases/build/*.graphml
