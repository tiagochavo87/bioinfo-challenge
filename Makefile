# Shortcuts (Linux/macOS/WSL). On Windows without make, use the VS Code tasks.
PY ?= python3
VENV = .venv
BIN = $(VENV)/bin
IMAGE = bioinfo-challenge

.PHONY: setup test genoqc-demo phylocompare-demo orthologfinder-demo evorate-demo variantscope-demo docker-build docker-test docker-shell clean
setup:
	$(PY) -m venv $(VENV)
	$(BIN)/pip install -U pip
	$(BIN)/pip install -r requirements.txt
	$(BIN)/pip install --no-deps -e 01-genoqc -e 02-phylocompare -e 03-orthologfinder -e 04-evorate -e 05-variantscope
test:
	$(BIN)/pytest 01-genoqc/tests -q
	$(BIN)/pytest 02-phylocompare/tests -q
	$(BIN)/pytest 03-orthologfinder/tests -q
	$(BIN)/pytest 04-evorate/tests -q
	$(BIN)/pytest 05-variantscope/tests -q
genoqc-demo:
	cd 01-genoqc && PATH=$(abspath $(BIN)):$$PATH $(MAKE) demo
phylocompare-demo:
	cd 02-phylocompare && PATH=$(abspath $(BIN)):$$PATH $(MAKE) demo
orthologfinder-demo:
	cd 03-orthologfinder && PATH=$(abspath $(BIN)):$$PATH $(MAKE) demo
evorate-demo:
	cd 04-evorate && PATH=$(abspath $(BIN)):$$PATH $(MAKE) demo
variantscope-demo:
	cd 05-variantscope && PATH=$(abspath $(BIN)):$$PATH $(MAKE) data demo
docker-build:
	docker build -t $(IMAGE) .
docker-test: docker-build
	docker run --rm -v "$(CURDIR)":/workspace $(IMAGE) pytest 01-genoqc/tests 02-phylocompare/tests 03-orthologfinder/tests 04-evorate/tests 05-variantscope/tests -q
docker-shell: docker-build
	docker run --rm -it -v "$(CURDIR)":/workspace $(IMAGE)
clean:
	rm -rf $(VENV)
	find . -name __pycache__ -prune -exec rm -rf {} +
