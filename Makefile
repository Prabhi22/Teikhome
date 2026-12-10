PYTHON ?= python
PORT ?= 8501

.PHONY: setup pipeline dashboard clean

setup:
	$(PYTHON) -m pip install -r requirements.txt

pipeline:
	$(PYTHON) load_data.py
	$(PYTHON) analysis.py

dashboard:
	@test -f cell_counts.db || $(MAKE) pipeline
	$(PYTHON) -m streamlit run dashboard.py --server.port $(PORT) --server.address 0.0.0.0 --server.headless true --browser.gatherUsageStats false

clean:
	rm -rf cell_counts.db outputs __pycache__
