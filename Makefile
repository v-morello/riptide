.DEFAULT_GOAL := help
PKG = riptide-ffa
DOCS_SPHINXOPTS = --fail-on-warning --nitpicky --keep-going

check-sdist: ## Build and smoke-test the source distribution in a temporary virtualenv
	@set -eu; \
	tmpdir="$$(mktemp -d)"; \
	on_exit() { \
		status=$$?; \
		if [ "$$status" -eq 0 ]; then \
			printf '\033[1;32m✅ Source distribution smoke test passed\033[0m\n'; \
		else \
			printf '\033[1;31m❌ Source distribution smoke test failed\033[0m\n' >&2; \
		fi; \
		rm -rf "$$tmpdir"; \
		exit "$$status"; \
	}; \
	trap on_exit EXIT; \
	python -m build --sdist --outdir "$$tmpdir/dist"; \
	python -m venv "$$tmpdir/venv"; \
	"$$tmpdir/venv/bin/python" -m pip install "$$tmpdir"/dist/*.tar.gz; \
	cd "$$tmpdir"; \
	"$$tmpdir/venv/bin/python" -c "import riptide; print(riptide.__version__)"; \
	"$$tmpdir/venv/bin/rffa" --help >/dev/null; \
	"$$tmpdir/venv/bin/rseek" --help >/dev/null

docs: ## Build clean HTML documentation in docs/build/html
	$(MAKE) -C docs clean html SPHINXOPTS="$(DOCS_SPHINXOPTS)"

install: ## Install the package in editable mode with all extra dependencies
	pip install -e '.[dev,docs]'

install-dev: ## Install the package in editable mode with dev dependencies
	pip install -e '.[dev]'

install-docs: ## Install the package in editable mode with docs dependencies
	pip install -e '.[docs]'

lint: ## Run the linter
	ruff check src tests

# GLORIOUS hack to autogenerate Makefile help
# This simply parses the double hashtags that follow each Makefile command
# https://marmelab.com/blog/2016/02/29/auto-documented-makefile.html
help: ## Print this help message
	@echo "Makefile help for ${PKG}"
	@echo "===================================================================="
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | sort | awk 'BEGIN {FS = ":.*?## "}; {printf "\033[36m%-20s\033[0m %s\n", $$1, $$2}'

test: ## Run the unit tests and print a coverage report
	pytest --cov=src/ --cov-report=term-missing

pgram-bench: ## Run the opt-in C++ periodogram benchmark
	pytest tests/benchmarks/periodogram_benchmark.py --benchmark-only

ci: ## Run all checks for continuous integration
	$(MAKE) lint
	$(MAKE) test
	$(MAKE) check-sdist
	$(MAKE) docs

.PHONY: pgram-bench check-sdist docs install install-dev install-docs lint help test ci
