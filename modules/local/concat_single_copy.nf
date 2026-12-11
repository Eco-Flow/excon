process CONCAT_SINGLE_COPY {
    tag "$meta.id"
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/eggnog-mapper:2.1.13--pyhdfd78af_2' :
        'biocontainers/eggnog-mapper:2.1.13--pyhdfd78af_2' }"

    input:
    tuple val(meta), path(orthofinder_dir), path(alignment_dir)

    output:
    tuple val(meta), path('supermatrix.faa')   , emit: alignment
    tuple val(meta), path('partitions.txt')    , emit: partitions
    // only if some species have identical sequences in the supermatrix (logged by main.nf)
    tuple val(meta), path('supermatrix_warning.txt'), emit: warnings, optional: true
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args  = task.ext.args ?: ''
    def model = params.iqtree_partition_model ?: 'AA'
    """
    concat_single_copy.py \\
        -m ${alignment_dir} \\
        -g ${orthofinder_dir}/Orthogroups/Orthogroups.tsv \\
        -o supermatrix.faa \\
        -p partitions.txt \\
        --model '${model}' \\
        --min-occupancy ${params.iqtree_min_occupancy} \\
        $args
    """

    stub:
    """
    touch supermatrix.faa
    touch partitions.txt
    """
}
