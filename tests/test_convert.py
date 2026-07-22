import json
import pandas as pd
from rdflib import Graph, URIRef
from rdflib.namespace import SKOS
from stages.convert import convert


def test_atom_index_semantics_and_nhex(tmp_path):
    row = {"molecule_id":"hexane","cyp_isoform":"CYP2E1","smiles":"CCCCCC","canonical_smiles":"CCCCCC","smiles_valid":True,"n_atoms":6,"n_heavy_atoms":6,"som_atoms":"[1, 4]","som_atoms_primary":"[1, 4]","som_atoms_secondary":"[]","som_atoms_tertiary":"[]","som_atoms_sdf0":"[1, 4]","som_atoms_sdf0_primary":"[1, 4]","som_atoms_sdf0_secondary":"[]","som_atoms_sdf0_tertiary":"[]","som_raw_primary":"2 5","som_raw_secondary":None,"som_raw_tertiary":None,"n_som":2,"mapping_verified":True,"citation":"Example","doi":None,"reference":"Zaretzki","source":"ATTNSOM"}
    source=tmp_path/'x.parquet'; pd.DataFrame([row]).to_parquet(source)
    out, report=tmp_path/'x.nt',tmp_path/'r.json'; c=convert(source,out,report)
    assert c['emitted_atom_annotations']==2 and c['atom_annotation_coverage']==1
    g=Graph().parse(out,format='nt'); compound=URIRef('https://biobricks.ai/compound/inchikey/VLKZOEOYAKHREP-UHFFFAOYSA-N')
    assert (compound,SKOS.exactMatch,URIRef('https://identifiers.org/cas/110-54-3')) in g
    assert any(str(s).endswith('/atom/1') for s in g.subjects())


def test_full_source_coverage(tmp_path):
    c=convert(out=tmp_path/'x.nt',report=tmp_path/'r.json')
    assert c['source_rows']==2003 and c['source_atom_annotations']==4163
    assert c['source_ranked_atom_assertions']==c['emitted_atom_annotations']==4164
    assert c['record_count_coverage']==c['atom_annotation_coverage']==c['identifier_coverage']==1
    assert c['n_hexane_rows']==2
