# Data-quality report: Deinococcus radiodurans

Run `20261206T213155Z_0fb8c1f1be41` · STRING 12.5 · edge threshold 0.7 (retrieved at STRING required_score 400)

## Species assignment
| item | value |
|---|---|
| NCBI taxon (configured) | 1299 |
| STRING taxon (expected) | 243230 |
| STRING taxa returned by identifier mapping | [243230] |
| UniProt organism ids among seeds | ['243230'] |
| all retained records match expected STRING taxon | True |

## Seeds (UniProtKB, GO-defined)
Query: `((go:0006979) OR (go:0098869) OR (go:0016209)) AND (taxonomy_id:1299)`

| item | value |
|---|---|
| UniProtKB entries for organism (context) | 3104 |
| seed records retrieved | 48 |
| seed fraction of organism entries | 0.0155 |
| seeds passing validation | 48 |
| seeds mapped to STRING | 47 |
| mapping rate | 0.9792 |

Excluded seed records:
_none_

Excluded mapping records:
- `unmapped_in_string`: 1

## Edges
| item | value |
|---|---|
| functional records retrieved | 104 |
| functional edges retained | 28 |
| physical-subnetwork records retrieved | 6 |
| physical-subnetwork edges retained | 5 |
| physical edges without functional counterpart | 0 |

Excluded functional records:
- `below_threshold`: 76

Excluded physical records:
- `below_threshold`: 1

## Network coverage
| item | value |
|---|---|
| nodes in graph | 47 |
| nodes with >=1 retained edge | 19 |
| isolated nodes (kept, flagged) | 28 |
| fraction of mapped seeds connected | 0.4043 |

## Annotation coverage
| item | value |
|---|---|
| nodes | 47 |
| with_uniprot_accession | 47 (1.0) |
| uniprot_reviewed | 18 (0.383) |
| with_gene_name | 19 (0.4043) |
| with_protein_name | 47 (1.0) |
| with_string_annotation | 47 (1.0) |
| with_seed_go_term_listed_verbatim | 6 (0.1277) |
| uniprot_xref_disagrees_with_string_mapping | 0 (0.0) |

## Graph summary statistics
| item | value |
|---|---|
| nodes | 47 |
| edges | 28 |
| isolated_nodes | 28 |
| density | 0.025902 |
| connected_components | 32 |
| largest_component_nodes | 6 |
| largest_component_fraction | 0.1277 |
| degree_mean | 1.1915 |
| degree_max | 5 |
| weighted_degree_mean | 0.9937 |
| edge_weight_min | 0.711 |
| edge_weight_median | 0.833 |
| edge_weight_max | 0.999 |
| average_clustering_unweighted | 0.2213 |
| edges_in_physical_subnetwork | 5 |
| edges_with_experiments_channel_score | 10 |

## Limitations
- STRING edges are functional associations (combined evidence channels), not physical interactions. `in_physical_subnetwork` marks pairs in STRING's physical-complex subnetwork, which is itself a scored prediction; `has_experiments_channel_score` reflects STRING's experiments channel, which can include evidence transferred from other organisms. Neither is equivalent to an experimentally confirmed physical interaction (e.g. from BioGRID/IntAct).
- Seeds are defined by GO annotation in UniProtKB, so the network covers only proteins already annotated to the configured terms; poorly annotated proteomes yield smaller seed sets.
- With string.add_nodes = 0 only interactions among seeds are retrieved; associations to non-seed proteins are outside the graph by design.
- STRING represents Deinococcus radiodurans by taxon 243230 (a single strain), not the configured species taxon 1299; results describe that strain's proteome.
- 28 of 47 seed proteins have no association at combined score >= 0.7 with another seed.
- 1 valid seed records were not carried into the graph at the identifier-mapping stage (see excluded_records.tsv).
