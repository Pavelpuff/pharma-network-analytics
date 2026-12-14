import pandas as pd
import pytest
from fastapi.testclient import TestClient

from src import api as api_module


@pytest.fixture
def client(monkeypatch):
    """Provides a TestClient with mocked in-memory pathway data."""
    mock_df = pd.DataFrame(
        [
            {"Pathway_Name": "Lepirudin Action Pathway", "Drug_Name": "Lepirudin"},
            {"Pathway_Name": "Lepirudin Action Pathway", "Drug_Name": "Calcium"},
            {"Pathway_Name": "Bivalirudin Action Pathway", "Drug_Name": "Calcium"},
        ]
    )
    monkeypatch.setattr(api_module, "DF_PATHWAYS", mock_df)
    return TestClient(api_module.app)


def test_get_drug_interactions_success_200(client):
    response = client.post("/drug_interactions/", json={"drug_name": "Calcium"})

    assert response.status_code == 200
    assert response.json() == {"drug_name": "Calcium", "interaction_count": 2}


def test_get_drug_interactions_not_found_404(client):
    response = client.post("/drug_interactions/", json={"drug_name": "NonExistentDrug"})

    assert response.status_code == 404
    assert "NonExistentDrug" in response.json()["detail"]


def test_get_drug_interactions_validation_error_422_missing_field(client):
    response = client.post("/drug_interactions/", json={})

    assert response.status_code == 422


def test_get_drug_interactions_validation_error_422_invalid_type(client):
    response = client.post("/drug_interactions/", json={"drug_name": None})

    assert response.status_code == 422


def test_get_drug_interactions_database_not_loaded_500(monkeypatch):
    monkeypatch.setattr(api_module, "DF_PATHWAYS", None)
    client = TestClient(api_module.app)

    response = client.post("/drug_interactions/", json={"drug_name": "Lepirudin"})

    assert response.status_code == 500
    assert response.json()["detail"] == "Database not loaded properly."