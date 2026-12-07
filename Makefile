# Shortcuts (Linux/macOS/WSL). On Windows without make, use the VS Code tasks.
PY ?= python3
VENV = .venv
BIN = $(VENV)/bin
IMAGE = bioinfo-challenge

.PHONY: setup test genoqc-demo phylocompare-demo orthologfinder-demo evorate-demo variantscope-demo genenetwork-demo promoterscan-demo proteinstability-demo biodataforge-demo bioautoreport-demo docker-build docker-test docker-shell clean
setup:
	$(PY) -m venv $(VENV)
	$(BIN)/pip install -U pip
	$(BIN)/pip install -r requirements.txt
	$(BIN)/pip install --no-deps -e 01-genoqc -e 02-phylocompare -e 03-orthologfinder -e 04-evorate -e 05-variantscope -e 06-genenetwork -e 07-promoterscan -e 08-proteinstability -e 09-biodataforge -e 10-bioautoreport
test:
	$(BIN)/pytest 01-genoqc/tests -q
	$(BIN)/pytest 02-phylocompare/tests -q
	$(BIN)/pytest 03-orthologfinder/tests -q
	$(BIN)/pytest 04-evorate/tests -q
	$(BIN)/pytest 05-variantscope/tests -q
	$(BIN)/pytest 06-genenetwork/tests -q
	$(BIN)/pytest 07-promoterscan/tests 08-proteinstability/tests 09-biodataforge/tests 10-bioautoreport/tests -q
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
genenetwork-demo:
	cd 06-genenetwork && PATH=$(abspath $(BIN)):$$PATH $(MAKE) demo
promoterscan-demo:
	cd 07-promoterscan && PATH=$(abspath $(BIN)):$$PATH $(MAKE) demo
proteinstability-demo:
	cd 08-proteinstability && PATH=$(abspath $(BIN)):$$PATH $(MAKE) demo
biodataforge-demo:
	cd 09-biodataforge && PATH=$(abspath $(BIN)):$$PATH $(MAKE) data demo
bioautoreport-demo:
	cd 10-bioautoreport && PATH=$(abspath $(BIN)):$$PATH $(MAKE) demo
docker-build:
	docker build -t $(IMAGE) .
docker-test: docker-build
	docker run --rm -v "$(CURDIR)":/workspace $(IMAGE) pytest 01-genoqc/tests 02-phylocompare/tests 03-orthologfinder/tests 04-evorate/tests 05-variantscope/tests 06-genenetwork/tests 07-promoterscan/tests 08-proteinstability/tests 09-biodataforge/tests 10-bioautoreport/tests -q
docker-shell: docker-build
	docker run --rm -it -v "$(CURDIR)":/workspace $(IMAGE)
clean:
	rm -rf $(VENV)
	find . -name __pycache__ -prune -exec rm -rf {} +
