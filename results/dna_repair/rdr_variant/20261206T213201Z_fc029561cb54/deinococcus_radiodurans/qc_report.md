# Data-quality report: Deinococcus radiodurans

Run `20261206T213201Z_fc029561cb54` · STRING 12.5 · edge threshold 0.7 (retrieved at STRING required_score 400)

## Species assignment
| item | value |
|---|---|
| NCBI taxon (configured) | 1299 |
| STRING taxon (expected) | 243230 |
| STRING taxa returned by identifier mapping | [243230] |
| UniProt organism ids among seeds | ['1299', '243230'] |
| all retained records match expected STRING taxon | True |

## Seeds (UniProtKB, GO-defined)
Query: `((go:0006281)) AND (taxonomy_id:1299)`

| item | value |
|---|---|
| UniProtKB entries for organism (context) | 3104 |
| seed records retrieved | 80 |
| seed fraction of organism entries | 0.0258 |
| seeds passing validation | 80 |
| seeds mapped to STRING | 75 |
| mapping rate | 0.9375 |

Excluded seed records:
_none_

Excluded mapping records:
- `unmapped_in_string`: 5

## Edges
| item | value |
|---|---|
| functional records retrieved | 452 |
| functional edges retained | 138 |
| physical-subnetwork records retrieved | 40 |
| physical-subnetwork edges retained | 15 |
| physical edges without functional counterpart | 0 |

Excluded functional records:
- `below_threshold`: 314

Excluded physical records:
- `below_threshold`: 25

## Network coverage
| item | value |
|---|---|
| nodes in graph | 75 |
| nodes with >=1 retained edge | 48 |
| isolated nodes (kept, flagged) | 27 |
| fraction of mapped seeds connected | 0.64 |

## Annotation coverage
| item | value |
|---|---|
| nodes | 75 |
| with_uniprot_accession | 75 (1.0) |
| uniprot_reviewed | 31 (0.4133) |
| with_gene_name | 36 (0.48) |
| with_protein_name | 75 (1.0) |
| with_string_annotation | 75 (1.0) |
| with_seed_go_term_listed_verbatim | 20 (0.2667) |
| uniprot_xref_disagrees_with_string_mapping | 0 (0.0) |

## Graph summary statistics
| item | value |
|---|---|
| nodes | 75 |
| edges | 138 |
| isolated_nodes | 27 |
| density | 0.04973 |
| connected_components | 28 |
| largest_component_nodes | 48 |
| largest_component_fraction | 0.64 |
| degree_mean | 3.68 |
| degree_max | 25 |
| weighted_degree_mean | 3.025 |
| edge_weight_min | 0.7 |
| edge_weight_median | 0.8105 |
| edge_weight_max | 0.999 |
| average_clustering_unweighted | 0.3484 |
| edges_in_physical_subnetwork | 15 |
| edges_with_experiments_channel_score | 47 |

## Limitations
- STRING edges are functional associations (combined evidence channels), not physical interactions. `in_physical_subnetwork` marks pairs in STRING's physical-complex subnetwork, which is itself a scored prediction; `has_experiments_channel_score` reflects STRING's experiments channel, which can include evidence transferred from other organisms. Neither is equivalent to an experimentally confirmed physical interaction (e.g. from BioGRID/IntAct).
- Seeds are defined by GO annotation in UniProtKB, so the network covers only proteins already annotated to the configured terms; poorly annotated proteomes yield smaller seed sets.
- With string.add_nodes = 0 only interactions among seeds are retrieved; associations to non-seed proteins are outside the graph by design.
- STRING represents Deinococcus radiodurans by taxon 243230 (a single strain), not the configured species taxon 1299; results describe that strain's proteome.
- 27 of 75 seed proteins have no association at combined score >= 0.7 with another seed.
- 5 valid seed records were not carried into the graph at the identifier-mapping stage (see excluded_records.tsv).
