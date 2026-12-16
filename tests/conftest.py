import pytest

from src import ingest


def pytest_collection_modifyitems(config, items):
    if ingest.data_root().exists() and any(ingest.data_root().iterdir()):
        return
    skip = pytest.mark.skip(reason="real Quantum Design data not found; run python scripts/download_data.py")
    for item in items:
        if "data" in item.keywords:
            item.add_marker(skip)


@pytest.fixture(scope="session")
def catalog():
    return ingest.load_catalog()


@pytest.fixture(scope="session")
def qc_results(catalog):
    from src import qc_checker

    return qc_checker.run_qc(catalog)
