import json
from pathlib import Path


def test_health_and_provenance_contract():
    root=Path(__file__).parents[1]
    review=json.loads((root/'reports/source-review.json').read_text())
    assert review['decision']=='distinct-incremental-graph'
    assert review['experimental_evidence']['unlisted_atoms']=='not asserted negative'
    assert json.loads((root/'health/ontology-policy.json').read_text())['min_score']>=80
