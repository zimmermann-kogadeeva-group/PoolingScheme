
SHELL = /bin/bash
ACTIVATE = source .venv/bin/activate 

.venv:
	python3 -m venv $@

.PHONY: install_packages
install_packages: .venv requirements.txt
	${ACTIVATE} && pip install -r requirements.txt

.PHONY: test_install
test_install: install_packages
	${ACTIVATE} && pip install -e ./

requirements.txt:
	${ACTIVATE} && pip freeze > $@

dist/pooling_scheme:
	pyinstaller --onefile -p pooling_scheme -n pooling_scheme pooling_scheme/gui.py

.git/hooks/pre-commit:
	ln -s ../../.pre-commit $@

.PHONY: install_precommit
install_precommit: .git/hooks/pre-commit

clean:
	rm -rf dist build pooling_scheme.egg-info \
		pooling_scheme/__pycache__/ pooling_scheme.spec
