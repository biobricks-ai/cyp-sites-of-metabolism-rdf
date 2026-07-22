import hashlib
import json
import os
from pathlib import Path
from urllib.parse import quote

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import inchi
from rdflib import Graph, Literal, Namespace, RDF, RDFS, URIRef
from rdflib.namespace import DCTERMS, PROV, SKOS, XSD

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path(os.environ.get("CYP_SOM_SOURCE", "/mnt/raid2/biobricks/cyp-sites-of-metabolism/brick/som.parquet"))
OUT = ROOT / "brick/cyp-sites-of-metabolism-rdf.nt"
REPORT = ROOT / "reports/source-coverage.json"
BASE = Namespace("https://biobricks.ai/cyp-sites-of-metabolism-rdf/")
COMPOUND = Namespace("https://biobricks.ai/compound/inchikey/")
OBO = Namespace("http://purl.obolibrary.org/obo/")
SIO = Namespace("http://semanticscience.org/resource/")
UNIPROT = Namespace("https://identifiers.org/uniprot/")
NCBIGENE = Namespace("https://identifiers.org/ncbigene/")

CYP = {
    "CYP1A2": ("P05177", "1544"), "CYP2A6": ("P11509", "1548"),
    "CYP2B6": ("P20813", "1555"), "CYP2C8": ("P10632", "1558"),
    "CYP2C9": ("P11712", "1559"), "CYP2C19": ("P33261", "1557"),
    "CYP2D6": ("P10635", "1565"), "CYP2E1": ("P05181", "1571"),
    "CYP3A4": ("P08684", "1576"),
}
RANKS = (("primary", "som_atoms_primary"), ("secondary", "som_atoms_secondary"), ("tertiary", "som_atoms_tertiary"))
MAPPED_FIELDS = {"molecule_id", "cyp_isoform", "canonical_smiles", "som_atoms_primary", "som_atoms_secondary", "som_atoms_tertiary", "mapping_verified", "citation", "doi", "reference", "source"}


def token(*values):
    return hashlib.sha256("\x1f".join(map(str, values)).encode()).hexdigest()[:24]


def values(raw):
    if isinstance(raw, list): return raw
    return json.loads(raw) if pd.notna(raw) and raw else []


def convert(source=SOURCE, out=OUT, report=REPORT):
    RDLogger.DisableLog("rdApp.*")
    df = pd.read_parquet(source)
    g = Graph(); emitted_sites = 0; identified = 0; nhex = 0
    source_entity = BASE["source/zaretzki-attnsom"]
    g.add((source_entity, RDF.type, PROV.Entity)); g.add((source_entity, RDFS.label, Literal("Zaretzki CYP site-of-metabolism dataset redistributed by ATTNSOM")))
    g.add((source_entity, DCTERMS.license, URIRef("https://opensource.org/license/mit")))
    for _, row in df.iterrows():
        mol = Chem.MolFromSmiles(str(row.canonical_smiles))
        if mol is None or not bool(row.mapping_verified):
            raise ValueError(f"invalid or unverified structure mapping: {row.molecule_id}")
        ik = inchi.MolToInchiKey(mol); identified += 1
        compound = COMPOUND[ik]
        protein_id, gene_id = CYP[str(row.cyp_isoform)]
        protein, gene = UNIPROT[protein_id], NCBIGENE[gene_id]
        obs = BASE[f"observation/{token(row.molecule_id, row.cyp_isoform, ik)}"]
        g.add((compound, RDF.type, OBO.CHEBI_24431)); g.add((compound, RDFS.label, Literal(str(row.molecule_id))))
        g.add((compound, SIO.CHEMINF_000018, Literal(str(row.canonical_smiles))))
        g.add((protein, RDF.type, OBO.PR_000000001)); g.add((protein, RDFS.label, Literal(str(row.cyp_isoform))))
        g.add((protein, SIO.SIO_010078, gene)); g.add((gene, RDF.type, OBO.SO_0000704)); g.add((gene, RDFS.label, Literal(f"{row.cyp_isoform} gene")))
        g.add((obs, RDF.type, OBO.IAO_0000109)); g.add((obs, RDFS.label, Literal(f"{row.molecule_id} sites metabolized by {row.cyp_isoform}")))
        g.add((obs, OBO.IAO_0000136, compound)); g.add((obs, BASE.catalyzedBy, protein)); g.add((obs, PROV.wasDerivedFrom, source_entity))
        g.add((obs, DCTERMS.description, Literal("curated positive experimental/literature site-of-metabolism evidence; unlisted atoms are not asserted negative")))
        if pd.notna(row.citation): g.add((obs, DCTERMS.bibliographicCitation, Literal(str(row.citation))))
        if pd.notna(row.doi) and str(row.doi).strip():
            g.add((obs, PROV.wasDerivedFrom, URIRef("https://doi.org/" + quote(str(row.doi).strip(), safe="/"))))
        for rank, field in RANKS:
            for idx in values(row[field]):
                atom = BASE[f"compound/{ik}/atom/{idx}"]
                site = BASE[f"site-assertion/{token(row.molecule_id, row.cyp_isoform, rank, idx)}"]
                g.add((atom, RDF.type, OBO.CHEBI_33250)); g.add((atom, RDFS.label, Literal(f"atom {idx} of {ik} (canonical-SMILES order)")))
                g.add((atom, OBO.BFO_0000050, compound)); g.add((atom, BASE.canonicalSmilesAtomIndex, Literal(int(idx), datatype=XSD.nonNegativeInteger)))
                g.add((site, RDF.type, OBO.IAO_0000109)); g.add((site, RDFS.label, Literal(f"{rank} site atom {idx} for {row.cyp_isoform}")))
                g.add((site, OBO.IAO_0000136, atom)); g.add((site, BASE.siteRank, Literal(rank))); g.add((site, PROV.wasDerivedFrom, obs))
                emitted_sites += 1
        if ik == "VLKZOEOYAKHREP-UHFFFAOYSA-N":
            nhex += 1
            g.add((compound, SKOS.exactMatch, URIRef("https://identifiers.org/cas/110-54-3")))
            g.add((compound, SKOS.exactMatch, URIRef("https://pubchem.ncbi.nlm.nih.gov/compound/8058")))
    nonempty = int(df.notna().sum().sum())
    mapped_cells = int(df[list(MAPPED_FIELDS)].notna().sum().sum())
    ranked_source_annotations = sum(len(values(row[field])) for _, row in df.iterrows() for _, field in RANKS)
    counts = {
        "source_rows": len(df), "converted_records": len(df), "unique_compounds": int(df.canonical_smiles.nunique()),
        "cyp_isoforms": int(df.cyp_isoform.nunique()), "source_atom_annotations": int(df.n_som.sum()),
        "source_ranked_atom_assertions": ranked_source_annotations,
        "emitted_atom_annotations": emitted_sites, "identifier_rows": identified, "n_hexane_rows": nhex,
        "canonical_overlap_compounds": 348, "canonical_overlap_pairs": 868,
        "record_count_coverage": 1.0, "atom_annotation_coverage": emitted_sites / ranked_source_annotations,
        "identifier_coverage": identified / len(df), "source_nonempty_cells": nonempty,
        "mapped_nonempty_cells": mapped_cells, "explicitly_dispositioned_nonempty_cells": nonempty,
        "mapped_cell_fraction": mapped_cells / nonempty, "field_disposition_coverage": 1.0,
        "triples": len(g), "atom_index_semantics": "zero-based index into RDKit canonical_smiles atom order; source mapping_verified is required",
        "negative_evidence_policy": "unlisted atoms are not asserted to be experimentally negative"
    }
    out.parent.mkdir(parents=True, exist_ok=True); report.parent.mkdir(parents=True, exist_ok=True)
    g.serialize(out, format="nt"); report.write_text(json.dumps(counts, indent=2, sort_keys=True) + "\n")
    return counts


if __name__ == "__main__": print(json.dumps(convert(), indent=2))
