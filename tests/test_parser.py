import pandas as pd
import pytest

from src.data_parser import DrugBankParser


@pytest.fixture(scope="module")
def setup_dummy_xml(tmp_path_factory):
    """Creates a temporary XML file covering all parsed DrugBank entities."""
    xml_content = """<?xml version="1.0" encoding="UTF-8"?>
    <drugbank xmlns="http://www.drugbank.ca">
        <drug type="biotech">
            <drugbank-id primary="true">DB00001</drugbank-id>
            <name>Lepirudin</name>
            <description>Thrombin inhibitor</description>
            <state>solid</state>
            <indication>Anticoagulation</indication>
            <mechanism-of-action>Direct thrombin inhibitor</mechanism-of-action>
            <groups>
                <group>approved</group>
                <group>experimental</group>
                <group>investigational</group>
            </groups>
            <synonyms>
                <synonym>Refludan</synonym>
                <synonym>Hirudin</synonym>
            </synonyms>
            <food-interactions>
                <food-interaction>Avoid anticoagulant herbs</food-interaction>
            </food-interactions>
            <products>
                <product>
                    <name>Refludan</name>
                    <labeller>Bayer</labeller>
                    <ndc-product-code>50419-150</ndc-product-code>
                    <dosage-form>Powder</dosage-form>
                    <route>Intravenous</route>
                    <strength>50 mg/1mL</strength>
                    <country>US</country>
                    <source>FDA NDC</source>
                </product>
            </products>
            <pathways>
                <pathway>
                    <smpdb-id>SMP0000278</smpdb-id>
                    <name>Lepirudin Action Pathway</name>
                    <category>drug_action</category>
                    <drugs>
                        <drug>
                            <drugbank-id>DB00001</drugbank-id>
                            <name>Lepirudin</name>
                        </drug>
                        <drug>
                            <drugbank-id>DB01373</drugbank-id>
                            <name>Calcium</name>
                        </drug>
                    </drugs>
                </pathway>
            </pathways>
            <drug-interactions>
                <drug-interaction>
                    <drugbank-id>DB06605</drugbank-id>
                    <name>Apixaban</name>
                </drug-interaction>
            </drug-interactions>
            <targets>
                <target>
                    <id>BE0000048</id>
                    <name>Prothrombin</name>
                    <polypeptide>
                        <name>Prothrombin</name>
                        <gene-name>F2</gene-name>
                        <chromosome-location>11</chromosome-location>
                        <cellular-location>Secreted</cellular-location>
                        <external-identifiers>
                            <external-identifier>
                                <resource>HGNC</resource>
                                <identifier>HGNC:3535</identifier>
                            </external-identifier>
                            <external-identifier>
                                <resource>GenAtlas</resource>
                                <identifier>F2</identifier>
                            </external-identifier>
                        </external-identifiers>
                    </polypeptide>
                </target>
            </targets>
        </drug>
    </drugbank>
    """
    temp_dir = tmp_path_factory.mktemp("data")
    xml_file = temp_dir / "test_drugbank.xml"
    xml_file.write_text(xml_content, encoding="utf-8")
    return str(xml_file)


@pytest.fixture(scope="module")
def empty_xml(tmp_path_factory):
    """Creates an empty valid DrugBank XML file for edge-case testing."""
    xml_content = """<?xml version="1.0" encoding="UTF-8"?>
    <drugbank xmlns="http://www.drugbank.ca"></drugbank>
    """
    temp_dir = tmp_path_factory.mktemp("empty_data")
    xml_file = temp_dir / "empty_drugbank.xml"
    xml_file.write_text(xml_content, encoding="utf-8")
    return str(xml_file)


def test_extract_basic_info(setup_dummy_xml):
    parser = DrugBankParser(setup_dummy_xml)
    df = parser.extract_basic_info()

    assert isinstance(df, pd.DataFrame)
    assert len(df) == 1  # Nested <drug> inside <pathway> must not be included
    assert df.iloc[0]["DrugBank_ID"] == "DB00001"
    assert df.iloc[0]["Name"] == "Lepirudin"
    assert df.iloc[0]["Type"] == "biotech"
    assert df.iloc[0]["Form"] == "solid"
    assert df.iloc[0]["Food_Interactions"] == "Avoid anticoagulant herbs"


def test_extract_drug_synonyms(setup_dummy_xml):
    parser = DrugBankParser(setup_dummy_xml)
    df = parser.extract_drug_synonyms()

    assert len(df) == 1
    assert df.iloc[0]["DrugBank_ID"] == "DB00001"
    assert df.iloc[0]["Synonyms"] == ["Refludan", "Hirudin"]


def test_extract_products(setup_dummy_xml):
    parser = DrugBankParser(setup_dummy_xml)
    df = parser.extract_products()

    assert len(df) == 1
    assert df.iloc[0]["Product_Name"] == "Refludan"
    assert df.iloc[0]["Manufacturer"] == "Bayer"
    assert df.iloc[0]["NDC_Code"] == "50419-150"
    assert df.iloc[0]["Regulatory_Agency"] == "FDA NDC"


def test_extract_pathways(setup_dummy_xml):
    parser = DrugBankParser(setup_dummy_xml)
    df = parser.extract_pathways()

    assert isinstance(df, pd.DataFrame)
    assert len(df) == 2  # Lepirudin + Calcium in the pathway
    assert "Calcium" in df["Drug_Name"].values
    assert df.iloc[0]["SMPDB_ID"] == "SMP0000278"


def test_extract_drug_interactions(setup_dummy_xml):
    parser = DrugBankParser(setup_dummy_xml)
    df = parser.extract_drug_interactions()

    assert len(df) == 1
    assert df.iloc[0]["Drug_A_ID"] == "DB00001"
    assert df.iloc[0]["Drug_A_Name"] == "Lepirudin"
    assert df.iloc[0]["Drug_B_ID"] == "DB06605"
    assert df.iloc[0]["Drug_B_Name"] == "Apixaban"


def test_extract_targets(setup_dummy_xml):
    parser = DrugBankParser(setup_dummy_xml)
    df = parser.extract_targets()

    assert len(df) == 1
    assert df.iloc[0]["Target_ID"] == "BE0000048"
    assert df.iloc[0]["Gene_Name"] == "F2"
    assert df.iloc[0]["GenAtlas_ID"] == "F2"
    assert df.iloc[0]["Source"] == "HGNC"
    assert df.iloc[0]["External_ID"] == "HGNC:3535"
    assert df.iloc[0]["Cellular_Location"] == "Secreted"


def test_extract_drug_statuses_deduplicates_groups(setup_dummy_xml):
    parser = DrugBankParser(setup_dummy_xml)
    df = parser.extract_drug_statuses()

    # experimental + investigational must collapse into a single row
    assert len(df) == 2
    assert list(df["Status_Group"]) == ["approved", "experimental/investigational"]


def test_empty_xml_edge_cases(empty_xml):
    parser = DrugBankParser(empty_xml)

    df_basic = parser.extract_basic_info()
    df_pathways = parser.extract_pathways()
    df_statuses = parser.extract_drug_statuses()

    assert df_basic.empty
    assert df_statuses.empty
    assert df_pathways.empty
    assert list(df_pathways.columns) == [
        "Pathway_Name",
        "Category",
        "SMPDB_ID",
        "Drug_Name",
        "DrugBank_ID",
    ]