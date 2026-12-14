# Pharmacological Network Analytics & EDA

![Python](https://img.shields.io/badge/Python-3.10%2B-blue?logo=python&logoColor=white)
![FastAPI](https://img.shields.io/badge/FastAPI-0.100%2B-009688?logo=fastapi&logoColor=white)
![lxml](https://img.shields.io/badge/lxml-Streaming%20XML-orange)
![NetworkX](https://img.shields.io/badge/NetworkX-3.0%2B-informational)
![Plotly](https://img.shields.io/badge/Plotly-Interactive%20EDA-3F4F75?logo=plotly&logoColor=white)
![uv](https://img.shields.io/badge/uv-Package%20Manager-purple)

An end-to-end Python ETL, exploratory data analysis (EDA), and REST API pipeline for extracting and modeling pharmacological relationships from the hierarchical **DrugBank** XML database.

The project parses deeply nested biomedical XML records into structured relational `pandas` DataFrames, builds drug–pathway and gene–drug–product interaction graphs with `NetworkX`, visualizes distributions via `Plotly`, and serves pathway interaction queries through a `FastAPI` service.

---

## Architecture & Data Pipeline

```mermaid
flowchart LR
    XML[(DrugBank XML)] -->|"lxml.iterparse (streaming)"| Parser[DrugBankParser]
    XML -->|"Synthetic scaling (20k records)"| Sim[XML Simulator]
    Sim -->|"Benchmark dataset"| Parser
    Parser --> DF[(Relational DataFrames)]
    DF --> Viz[PharmaVisualizer<br/>NetworkX & Plotly]
    DF --> API[FastAPI Service<br/>POST /drug_interactions/]
    Viz --> NB[EDA Notebook]
```

### Core Components

| Module | Responsibility | Key Technologies |
| :--- | :--- | :--- |
| **`src/data_parser.py`** | Streaming XML extraction (`DrugBankParser`) with incremental DOM tree clearing (`_clear_element`) to keep memory usage bounded on large files. | `lxml`, `pandas` |
| **`src/network_visualizer.py`** | Graph modeling and EDA charts (`PharmaVisualizer`): synonym star-graphs, bipartite drug–pathway graphs, multi-level `Gene → Drug → Product` networks, and interactive distributions. | `NetworkX`, `Matplotlib`, `Plotly` |
| **`src/api.py`** | REST API wrapping pathway analytics with request/response schema validation and HTTP error handling. | `FastAPI`, `Pydantic`, `Uvicorn` |
| **`src/xml_simulator.py`** | Generates synthetic DrugBank-formatted XML dumps (up to 20,000+ records) by sampling attribute pools from existing entries for scalability testing. | `xml.etree.ElementTree` |
| **`tests/`** | Isolated unit tests for all 7 parser methods (`test_parser.py`) and FastAPI endpoint validation tests (`test_api.py`) using `pytest` fixtures and `TestClient`. | `pytest`, `TestClient` |

---

## Extracted Entities

`DrugBankParser` transforms nested XML elements into 7 normalized tables:

* **Basic Drug Metadata:** DrugBank ID, name, type (`biotech` / `small molecule`), state, indication, mechanism of action, food interactions.
* **Synonyms:** Chemical and commercial aliases mapped per drug.
* **Market Products:** Product names, manufacturers, NDC codes, dosage forms, routes, strengths, and regulatory agencies (`FDA`, `EMA`, `DPD`).
* **Biological Pathways:** SMPDB IDs, pathway names, categories, and interacting active ingredients.
* **Drug–Drug Interactions (DDI):** Pairwise interacting drug entities.
* **Target Proteins:** Target IDs, polypeptides, HGNC/GenAtlas identifiers, gene names, chromosomal and cellular locations.
* **Approval Statuses:** Regulatory pipeline groupings (`approved`, `experimental/investigational`, `withdrawn`, `vet_approved`).

---

## Visualizations & EDA

All exploratory analyses and graph outputs are available in [`drugbank_network_analytics_eda.ipynb`](drugbank_network_analytics_eda.ipynb), including:

* **Bipartite Drug–Pathway Network:** Isolates shared metabolic and drug-action pathways across active ingredients.
* **Multi-Level Target Network (`Gene → Active Drug → Market Product`):** Connects biological targets (e.g., `F2` / Prothrombin) to commercial pharmaceutical products.
* **Interactive Plotly Charts:** Pathway counts per drug, target cellular localization breakdown, regulatory approval distribution, and DDI volume histograms.

![Bipartite Drug-Pathway Network](assets/bipartite_graph.png)

---

## Project Structure

```text
pharma-network-analytics/
├── assets/
│   └── bipartite_graph.png                 # Exported network visualization
├── data/
│   └── drugbank_partial.xml                # Source DrugBank XML subset
├── src/
│   ├── api.py                              # FastAPI application
│   ├── data_parser.py                      # Memory-efficient lxml ETL parser
│   ├── network_visualizer.py               # NetworkX & Plotly visualization module
│   └── xml_simulator.py                    # 20k-record synthetic XML generator
├── tests/
│   ├── test_api.py                         # FastAPI endpoint & validation tests (TestClient)
│   └── test_parser.py                      # Unit tests for all parser methods & edge cases
├── drugbank_network_analytics_eda.ipynb    # Full EDA & visualization walkthrough
├── pyproject.toml                          # Project metadata & dependencies
└── README.md
```

---

## Quick Start

This project uses [`uv`](https://docs.astral.sh/uv/) for reproducible dependency management.

### 1. Setup

```bash
git clone https://github.com/Pavelpuff/pharma-network-analytics.git
cd pharma-network-analytics
uv sync
```

> **Note:** Place your DrugBank XML subset at `data/drugbank_partial.xml` before running the simulator, EDA notebook, or API server. Unit tests run completely standalone using dummy fixtures.

### 2. Run Unit Tests

```bash
uv run pytest tests/ -v
```

### 3. Generate a 20,000-Record Synthetic Dataset

```bash
uv run python -m src.xml_simulator
# Output: data/drugbank_partial_and_generated.xml
```

### 4. Launch the REST API

```bash
uv run uvicorn src.api:app --reload
```

Interactive Swagger documentation will be available at `http://127.0.0.1:8000/docs`.

---

## API Usage

### `POST /drug_interactions/`

Returns the number of biological pathways associated with a given drug name.

**Request:**

```bash
curl -X POST "http://127.0.0.1:8000/drug_interactions/" \
  -H "Content-Type: application/json" \
  -d '{"drug_name": "Lepirudin"}'
```

**Response (`200 OK`):**

```json
{
  "drug_name": "Lepirudin",
  "interaction_count": 1
}
```

**Error Responses:**
* `404 Not Found` — Drug not found in the dataset or has no mapped pathways.
* `422 Unprocessable Entity` — Invalid request payload (validated via Pydantic).
* `500 Internal Server Error` — XML dataset failed to load at startup.