# cyp-sites-of-metabolism-rdf

Atom-resolved RDF for the Zaretzki/XenoSite CYP site-of-metabolism benchmark redistributed by ATTNSOM. It complements `cyp450-rdf`: 348 compounds and 868 compound–isoform pairs overlap, but the canonical graph has no atom-level metabolic-site assertions.

Each compound uses a standard InChIKey hub. CYP proteins use canonical UniProt accessions and link to NCBI Gene identifiers. Every atom URI carries a zero-based index into the emitted RDKit `canonical_smiles`; conversion requires the source's round-trip `mapping_verified` flag. Primary, secondary, and tertiary positive sites remain separate. Unlisted atoms are deliberately not treated as negative experimental findings.

The graph retains row citations and DOI provenance. It excludes ATTNSOM predictions and other model output.
