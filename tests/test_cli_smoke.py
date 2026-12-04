from pathlib import Path

import matplotlib
import pytest

matplotlib.use("Agg")

from virheat import command  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent


def test_cli_example_data_with_cluster_dendrogram(tmp_path):
    out_dir = tmp_path / "out"
    command.main([
        str(REPO_ROOT / "example_data"),
        str(out_dir),
        "-r", "NC_045512",
        "-g", str(REPO_ROOT / "example_data" / "SARS-CoV-2.gff3"),
        "-t", "0.2", "1",
        "--cluster", "ward",
        "--name", "clustered.png",
    ])
    plot_file = out_dir / "clustered.png"
    assert plot_file.is_file() and plot_file.stat().st_size > 0


def test_cli_example_mave_scores_and_cluster(tmp_path):
    out_dir = tmp_path / "out_mave"
    command.main([
        str(REPO_ROOT / "example_mave_data"),
        str(out_dir),
        "-r", "NC_045512.2",
        "-g", str(REPO_ROOT / "example_mave_data" / "SARS-CoV-2.gff3"),
        "--scores", str(REPO_ROOT / "example_mave_data" / "MaveExpRBD.csv"), "AA", "score", "MAVEexpression",
        "-z", "20000", "25000",
        "-t", "0.4", "1",
        "--cluster",
        "--name", "mave_clustered.png",
    ])
    plot_file = out_dir / "mave_clustered.png"
    assert plot_file.is_file() and plot_file.stat().st_size > 0


def test_cli_rejects_sort_and_cluster_together(tmp_path):
    with pytest.raises(SystemExit):
        command.main([
            str(REPO_ROOT / "example_data"),
            str(tmp_path),
            "-r", "NC_045512",
            "-l", "29903",
            "--sort",
            "--cluster",
        ])


def test_cli_gff3_header_region_fallback(tmp_path):
    in_dir = tmp_path / "in"
    out_dir = tmp_path / "out"
    in_dir.mkdir()
    (in_dir / "s1.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "REF1\t150\t.\tA\tG\t50\tPASS\tAF=0.8\n",
        encoding="utf-8",
    )
    (in_dir / "s2.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "REF1\t300\t.\tC\tT\t50\tPASS\tAF=0.6\n",
        encoding="utf-8",
    )
    gff = tmp_path / "header_only_region.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "##sequence-region REF1 1 1000\n"
        "REF1\tGenBank\tgene\t100\t400\t.\t+\t.\tID=g1;Name=Gene1;\n",
        encoding="utf-8",
    )

    command.main([
        str(in_dir),
        str(out_dir),
        "-r", "REF1",
        "-g", str(gff),
        "--no-delete",
        "--name", "fallback.png",
    ])
    plot_file = out_dir / "fallback.png"
    assert plot_file.is_file() and plot_file.stat().st_size > 0


def test_cli_gff3_with_genome_length_fallback_and_cluster_metric_warning(tmp_path, capsys):
    in_dir = tmp_path / "in"
    out_dir = tmp_path / "out"
    in_dir.mkdir()
    (in_dir / "s1.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "REF1\t150\t.\tA\tG\t50\tPASS\tAF=0.8\n",
        encoding="utf-8",
    )
    # GFF3 has neither a 'region' feature nor a '##sequence-region' header
    gff = tmp_path / "bare.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "REF1\tGenBank\tgene\t100\t400\t.\t+\t.\tID=g1;Name=Gene1;\n",
        encoding="utf-8",
    )

    command.main([
        str(in_dir),
        str(out_dir),
        "-r", "REF1",
        "-g", str(gff),
        "-l", "1000",
        "--cluster-metric", "cosine",
        "--name", "bare_gff.png",
    ])
    assert (out_dir / "bare_gff.png").is_file()
    assert "--cluster-metric has no effect without --cluster" in capsys.readouterr().out


def test_cli_missing_input_directory_error(tmp_path):
    with pytest.raises(SystemExit, match="does not exist"):
        command.main([
            str(tmp_path / "no_such_dir"),
            str(tmp_path / "out"),
            "-r", "REF1",
            "-l", "1000",
        ])
