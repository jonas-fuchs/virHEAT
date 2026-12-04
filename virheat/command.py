"""
contains the main workflow of virHEAT
"""
# BUILT-INS
import argparse
import math
import os
import sys

# LIB
import matplotlib.pyplot as plt
from matplotlib import cm, colors

# virHEAT
from virheat import __version__
from virheat.scripts import data_prep, plotting


def get_args(sysargs):
    """
    arg parsing for virheat
    """
    parser = argparse.ArgumentParser(
        usage='''\tvirheat <folder containing input files (vcf/tsv)> <output dir> -r -l/-g [additional arguments]''')
    parser.add_argument(
        "input",
        nargs=2,
        help="folder containing input files and output folder"
    )
    parser.add_argument(
        "-r",
        "--reference",
        type=str,
        metavar="ref_id",
        required=True,
        default=None,
        help="reference identifier"
    )
    parser.add_argument(
        "--name",
        type=str,
        metavar="virHEAT_plot.pdf",
        default="virHEAT_plot.pdf",
        help="plot name and file type (pdf, png, svg, jpg). Default: virHEAT_plot.pdf"
    )
    parser.add_argument(
        "-l",
        "--genome-length",
        type=int,
        metavar="LENGTH",
        default=None,
        help="length of the genome (needed if gff3 is not provided, or as fallback/override with -g)"
    )
    parser.add_argument(
        "-g",
        "--gff3-path",
        type=str,
        metavar="PATH",
        default=None,
        help="path to gff3 (needed if length is not provided)"
    )
    parser.add_argument(
        "-a",
        "--gff3-annotations",
        type=str,
        action="store",
        metavar="gene",
        nargs="*",
        default=["gene"],
        help="annotations to display from gff3 file (standard: gene). Multiple possible."
    )
    parser.add_argument(
        "--gene-arrows",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="show genes as arrows"
    )
    parser.add_argument(
        "-t",
        "--threshold",
        type=float,
        nargs=2,
        metavar=("MIN", "MAX"),
        default=[0,1],
        help="display variant frequencies between upper and lower thresholds (0-1)"
    )
    parser.add_argument(
        "--delete",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="delete mutations that are present in all samples and their maximum frequency divergence is smaller than 0.5"
    )
    parser.add_argument(
        "-n",
        "--delete-n",
        type=int,
        metavar="N",
        default=None,
        help="do not show mutations that occur n times or less (default: Do not delete)"
    )
    parser.add_argument(
        "-z",
        "--zoom",
        type=int,
        metavar=("start", "stop"),
        nargs=2,
        help="restrict the plot to a specific genomic region."
    )
    parser.add_argument(
        "--sort",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="sort sample names alphanumerically"
    )
    parser.add_argument(
        "--cluster",
        nargs="?",
        const="average",
        default=None,
        choices=data_prep.CLUSTER_METHODS,
        help="sort rows by hierarchical clustering of the mutation matrix and draw a dendrogram (default method: average)"
    )
    parser.add_argument(
        "--cluster-metric",
        type=str,
        default=None,
        choices=data_prep.CLUSTER_METRICS,
        help="distance metric for row hierarchical clustering (default: euclidean)"
    )
    parser.add_argument(
        "--min-cov",
        type=int,
        metavar="COV",
        default=20,
        help="display mutations covered at least x time (only if per base cov tsv files are provided)"
    )
    parser.add_argument(
        "-s", "--scores",
        metavar=('scores_file', 'pos_col', 'score_col', 'score_name'),
        nargs=4,
        action='append',
        help="Experimental setting (specific for SARS-CoV-2)! Specify scores to be added to the plot by providing a CSV file containing scores, along with its column for amino-acid positions, its column for scores, and descriptive score names (e.g., expression, binding, antibody escape, etc.). This option can be used multiple times to include multiple sets of scores."
    )
    parser.add_argument(
        "-v",
        "--version",
        action='version',
        version=f"virheat {__version__}"
    )
    if len(sysargs) < 1:
        parser.print_help()
        sys.exit(-1)
    else:
        return parser.parse_args(sysargs)


def main(sysargs=None):
    """
    main function for data extraction and plotting
    """
    if sysargs is None:
        sysargs = sys.argv[1:]

    # parse args
    args = get_args(sysargs)

    # get vcf files and sort
    if not os.path.isdir(args.input[0]):
        sys.exit(f"\033[31m\033[1mERROR:\033[0m Input directory '{args.input[0]}' does not exist.")
    vcf_files = data_prep.get_files(args.input[0], "vcf")
    if args.sort and args.cluster is not None:
        sys.exit('\033[31m\033[1mERROR:\033[0m Cannot use --sort and --cluster simultaneously.')
    if args.cluster is None and args.cluster_metric is not None:
        print("\033[33m\033[1mWARNING:\033[0m --cluster-metric has no effect without --cluster.")
    cluster_metric = args.cluster_metric or "euclidean"
    if args.cluster is not None and args.cluster in data_prep.EUCLIDEAN_ONLY_METHODS and cluster_metric != "euclidean":
        sys.exit(
            f"\033[31m\033[1mERROR:\033[0m Clustering method '{args.cluster}' requires metric 'euclidean' "
            f"(got '{cluster_metric}')."
        )
    if args.genome_length is not None and args.genome_length <= 0:
        sys.exit('\033[31m\033[1mERROR:\033[0m Genome length must be greater than zero.')
    if args.sort:
        vcf_files = sorted(vcf_files, key=lambda x: data_prep.get_digit_and_alpha(os.path.basename(x)))
    elif args.cluster is not None:
        vcf_files = sorted(vcf_files, key=lambda x: os.path.basename(x))

    # some sanity checks for arguments
    if args.threshold[0] >= args.threshold[1]:
        sys.exit('\033[31m\033[1mERROR:\033[0m Upper threshold must be greater than lower threshold')
    for threshold in args.threshold:
        if not 0 <= threshold <= 1:
            sys.exit('\033[31m\033[1mERROR:\033[0m Thresholds must be between 0 and 1')
    if args.zoom:
        if args.zoom[0] >= args.zoom[1]:
            sys.exit('\033[31m\033[1mERROR:\033[0m Upper zoom must be greater than lower zoom.')
        if args.zoom[0] < 0 or args.zoom[1] < 0:
            sys.exit('\033[31m\033[1mERROR:\033[0m No negative zoom levels allowed.')
    if args.min_cov < 0:
        sys.exit('\033[31m\033[1mERROR:\033[0m Min coverage must be greater than zero.')

    # extract vcf info
    n_scores = 0
    if not vcf_files:
        sys.exit("\033[31m\033[1mERROR:\033[0m No VCF files provided")
    else:
        if args.scores:
            frequency_lists, unique_mutations, file_names = data_prep.extract_vcf_data(vcf_files, args.reference, threshold=args.threshold, scores=True)
            n_scores = len(args.scores)
        else:
            frequency_lists, unique_mutations, file_names = data_prep.extract_vcf_data(vcf_files, args.reference, threshold=args.threshold)

    if args.zoom:
        unique_mutations = data_prep.zoom_to_genomic_regions(unique_mutations, args.zoom)
    frequency_array = data_prep.create_freq_array(unique_mutations, frequency_lists)

    # enables the deletion option only if more than 1 vcf file is provided
    if len(vcf_files) > 1:
        # user specified delete options (removes mutations based on various rationales)
        if args.delete:
            frequency_array = data_prep.delete_common_mutations(frequency_array, unique_mutations)
        if args.delete_n is not None:
            frequency_array = data_prep.delete_n_mutations(frequency_array, unique_mutations, args.delete_n)

    # define relative locations of all items in the plot
    n_samples, n_mutations = len(frequency_array), len(frequency_array[0])
    if n_mutations == 0:
        sys.exit("\033[31m\033[1mERROR:\033[0m Frequency array seems to be empty. There is nothing to plot.")

    linkage_matrix = None
    if args.cluster is not None:
        try:
            frequency_array, file_names, linkage_matrix = data_prep.cluster_rows(
                frequency_array, file_names, method=args.cluster, metric=cluster_metric
            )
        except ValueError as exc:
            sys.exit(f"\033[31m\033[1mERROR:\033[0m {exc}")

    # annotate low coverage if per base coverage from qualimap was provided
    data_prep.annotate_non_covered_regions(args.input[0], args.min_cov, frequency_array, file_names, unique_mutations, args.reference)
    if n_samples < 4:
        genome_y_location = 2
    else:
        genome_y_location = math.log2(n_samples)

    # gff3 data extraction and define y coordinates
    if args.gff3_path is not None:
        gff3_info = data_prep.parse_gff3(args.gff3_path, args.reference)
        genome_end = args.genome_length if args.genome_length is not None else data_prep.get_genome_end(gff3_info)
        genes_with_mutations, n_tracks = data_prep.create_track_dict(unique_mutations, gff3_info, args.gff3_annotations)
    elif args.genome_length is not None:
        genome_end = args.genome_length
        n_tracks = 0
    else:
        sys.exit("\033[31m\033[1mERROR:\033[0m Provide either a gff3 file (-g) or the length (-l) of the genome which you used for mapping")

    # final sanity check for zoom levels
    if args.zoom:
        if args.zoom[1] > genome_end:
            sys.exit('\033[31m\033[1mERROR:\033[0m Zoom upper level cannot be greater than reference length.')

    # define min y coordinate
    if n_tracks != 0 or n_scores != 0:
        min_y_location = genome_y_location + genome_y_location / 2 * (n_tracks + n_scores + 2)
    else:
        min_y_location = genome_y_location

    # define size of the plot
    y_size = n_mutations*0.4
    if args.scores:
        x_size = y_size * (n_samples + min_y_location + n_scores) / n_mutations
    else:
        x_size = y_size*(n_samples + min_y_location)/n_mutations
    x_size = x_size-x_size*0.15  # compensate of heatmap annotation

    # ini the fig
    fig, ax = plt.subplots(figsize=[y_size, x_size])

    # define boundaries for the plot
    if args.zoom:
        start, stop = args.zoom[0], args.zoom[1]
        # rescue plot if invalid zoom values are given
        if args.zoom[0] < 0:
            start = 0
        if args.zoom[1] > genome_end:
            stop = genome_end
    else:
        start, stop = 0, genome_end

    # plot all common elements
    cmap = plt.get_cmap("gist_heat_r").copy()
    cmap.set_bad('silver', 1.)
    cmap_cells = cm.ScalarMappable(norm=colors.Normalize(0, 1), cmap=cmap)
    plotting.create_heatmap(ax, frequency_array, cmap_cells)
    mutation_set = plotting.create_genome_vis(ax, genome_y_location, n_mutations, unique_mutations, start, stop)
    plotting.create_axis(ax, n_mutations, min_y_location, n_samples, file_names, start, stop, genome_y_location,
                         unique_mutations, args.reference)
    plotting.create_mutation_legend(mutation_set, min_y_location, n_samples, n_scores)
    plotting.create_colorbar(args.threshold, cmap_cells, min_y_location, n_samples, ax)
    # plot gene track
    if args.gff3_path is not None:
        if genes_with_mutations:
            # distinct colors for the genes
            cmap_genes = plt.get_cmap('tab20', len(genes_with_mutations))
            colors_genes = [cmap_genes(i) for i in range(len(genes_with_mutations))]
            # plot gene track
            plotting.create_gene_vis(ax, genes_with_mutations, n_mutations, y_size, n_tracks, start, stop, min_y_location, genome_y_location, colors_genes, n_scores, show_arrows=args.gene_arrows)
    # plot scores as track below the gene/genome track
    if args.scores:
        score_count = 1
        for score_params in args.scores:
            scores_file, pos_col, score_col, score_name = score_params
            unique_scores = data_prep.extract_scores(unique_mutations, scores_file, pos_col, score_col)
            track_created = plotting.create_scores_vis(ax, genome_y_location, n_mutations, n_tracks, unique_scores, start, stop, score_count, score_name)
            if track_created:  # only creates a track if it finds mutations to annotate
                score_count += 1
    if linkage_matrix is not None:
        plotting.create_dendrogram(fig, ax, linkage_matrix, n_samples)

    # create output folder
    if not os.path.exists(args.input[1]):
        os.makedirs(args.input[1])

    # save fig
    fig.savefig(os.path.join(args.input[1], args.name), bbox_inches="tight")
    plt.close(fig)

