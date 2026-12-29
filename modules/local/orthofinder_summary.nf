process ORTHOFINDER_SUMMARY {
    tag "${results.name}"
    label 'process_single'

    // Picks out of an OrthoFinder run directory what is published without
    // --save_orthofinder_full: the orthogroup tables, summary statistics and species
    // trees, not the gene trees, alignments, per-orthogroup sequences, pairwise orthologs
    // or WorkingDirectory. It runs nothing: its outputs are paths inside the staged run
    // directory, so publishDir copies just those (Nextflow publishes a directory output
    // whole, and drops outputs nested in it, so the OrthoFinder steps can't do this
    // themselves).

    input:
    tuple val(meta), path(results)

    output:
    tuple val(meta), path("${results.name}/{Orthogroups,Phylogenetic_Hierarchical_Orthogroups,Comparative_Genomics_Statistics,Gene_Duplication_Events,Citation.txt,Log.txt}"), emit: summary, optional: true
    tuple val(meta), path("${results.name}/Species_Tree/*.txt")                                                                                                                  , emit: species_trees, optional: true

    script:
    """
    true
    """
}
