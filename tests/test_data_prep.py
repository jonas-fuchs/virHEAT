import numpy as np
import pytest

from virheat.scripts import data_prep


def _write(path, text):
    path.write_text(text.lstrip("\n"), encoding="utf-8")
    return path


def test_read_vcf_exact_reference_match_and_info_equals(tmp_path):
    vcf = _write(
        tmp_path / "sample.vcf",
        """
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
HSV_1_UL5\t100\t.\tA\tG\t50\tPASS\tAF=0.5;NOTE=a=b
HSV_1_UL52\t200\t.\tC\tT\t50\tPASS\tAF=0.9
""",
    )

    parsed = data_prep.read_vcf(vcf, "HSV_1_UL5")
    assert parsed["#CHROM"] == ["HSV_1_UL5"]
    assert parsed["POS"] == [100]
    assert parsed["AF"] == [0.5]
    assert parsed["NOTE"] == ["a=b"]


def test_extract_vcf_data_guards_missing_chrom_header(tmp_path):
    bad_vcf = _write(tmp_path / "broken.vcf", "not a valid vcf\n")
    good_vcf = _write(
        tmp_path / "good.vcf",
        """
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
REF1\t42\t.\tA\tT\t50\tPASS\tAF=0.75
""",
    )

    assert data_prep.read_vcf(bad_vcf, "REF1") == {}
    freq_lists, unique_muts, names = data_prep.extract_vcf_data([bad_vcf, good_vcf], "REF1")
    assert names == ["broken", "good"]
    assert freq_lists[0] == []
    assert unique_muts == ["42_A_T_SNV"]


def test_extract_vcf_data_threshold_and_deterministic_order(tmp_path):
    vcf = _write(
        tmp_path / "s1.vcf",
        """
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
REF1\t50\t.\tATG\tA\t50\tPASS\tAF=0.6
REF1\t50\t.\tA\tG\t50\tPASS\tAF=0.4
REF1\t10\t.\tC\tT\t50\tPASS\tAF=0.05
""",
    )

    _, unique_muts, _ = data_prep.extract_vcf_data([vcf], "REF1", threshold=[0.2, 1.0])
    assert unique_muts == ["50_ATG_A_DEL", "50_A_G_SNV"]


def test_create_freq_array_float_dtype_and_non_covered_nan(tmp_path):
    unique_muts = ["10_A_G_SNV", "20_C_T_SNV", "30_G_A_SNV"]
    # Integer-only AF values (0 and 1) previously created an int array that crashed on NaN assignment.
    freq_lists = [[("10_A_G_SNV", 1), ("20_C_T_SNV", 0)]]

    arr = data_prep.create_freq_array(unique_muts, freq_lists)
    assert arr.dtype == np.float64
    assert np.array_equal(arr, np.array([[1.0, 0.0, 0.0]]))

    _write(
        tmp_path / "s1.tsv",
        """
#chr\tpos\tcoverage
REF1\t10\t50
REF1\t20\t5
REF10\t30\t100
""",
    )
    masked = data_prep.annotate_non_covered_regions(
        tmp_path, min_coverage=20, frequency_array=arr, file_names=["s1"],
        unique_mutations=unique_muts, reference="REF1",
    )
    assert arr[0, 0] == 1.0
    assert np.isnan(arr[0, 1])  # freq == 0 and coverage 5 <= 20
    assert np.isnan(arr[0, 2])  # position 30 missing for REF1 (only present on REF10)
    assert list(masked.mask[0]) == [False, True, True]


def test_delete_common_delete_n_and_zoom():
    muts = ["10_A_G_SNV", "20_C_T_SNV", "30_G_A_SNV", "40_T_C_SNV"]
    arr = np.array([
        [0.9, 0.9, 0.5, 0.0],
        [0.8, 0.1, 0.0, 0.0],
    ], dtype=float)

    # col 0: common with diff 0.1 < 0.5 -> deleted
    # col 1: common with diff 0.8 >= 0.5 -> kept
    # col 2: present in 1 sample -> kept
    # col 3: all zero -> deleted
    arr_filtered = data_prep.delete_common_mutations(arr, muts)
    assert muts == ["20_C_T_SNV", "30_G_A_SNV"]
    assert arr_filtered.shape == (2, 2)

    # delete mutations occurring <= 1 time -> col 1 ("30_G_A_SNV") deleted
    arr_filtered = data_prep.delete_n_mutations(arr_filtered, muts, min_mut=1)
    assert muts == ["20_C_T_SNV"]
    assert arr_filtered.shape == (2, 1)

    assert data_prep.zoom_to_genomic_regions(["5_A_G_SNV", "20_C_T_SNV", "100_G_A_SNV"], [10, 50]) == ["20_C_T_SNV"]


def test_parse_gff3_exact_reference_and_trailing_semicolon(tmp_path):
    gff = _write(
        tmp_path / "test.gff3",
        """
##gff-version 3
##sequence-region HSV_1_UL5 1 1000
##sequence-region HSV_1_UL52 1 5000
HSV_1_UL5\tRefSeq\tregion\t1\t1000\t.\t+\t.\tID=reg1;
HSV_1_UL5\tRefSeq\tgene\t10\t200\t.\t+\t.\tID=g1;Name=UL5;Note=k=v;
HSV_1_UL52\tRefSeq\tgene\t10\t4000\t.\t+\t.\tID=g2;Name=UL52;
""",
    )

    parsed = data_prep.parse_gff3(gff, "HSV_1_UL5")
    assert set(parsed["gene"].keys()) == {"g1"}
    assert parsed["gene"]["g1"]["Name"] == "UL5"
    assert parsed["gene"]["g1"]["Note"] == "k=v"
    assert data_prep.get_genome_end(parsed) == 1000


def test_parse_gff3_sequence_region_header_fallback(tmp_path):
    gff = _write(
        tmp_path / "genbank_style.gff3",
        """
##gff-version 3
##sequence-region REF10 1 9999
##sequence-region REF1 1 2500
REF1\tGenBank\tgene\t100\t500\t.\t+\t.\tID=gene1;Name=ORF1;
""",
    )

    parsed = data_prep.parse_gff3(gff, "REF1")
    assert data_prep.get_genome_end(parsed) == 2500


def test_parse_gff3_missing_region_and_header_exits(tmp_path):
    gff = _write(
        tmp_path / "no_region.gff3",
        """
##gff-version 3
REF1\tGenBank\tgene\t100\t500\t.\t+\t.\tID=gene1;Name=ORF1
""",
    )

    parsed = data_prep.parse_gff3(gff, "REF1")
    with pytest.raises(SystemExit):
        data_prep.get_genome_end(parsed)


def test_create_track_dict_inclusive_stop_and_overlap():
    gff_info = {
        "gene": {
            "g1": {"Name": "GeneA", "start": 100, "stop": 200, "strand": "+"},
            "g2": {"Name": "GeneB", "start": 150, "stop": 300, "strand": "-"},
        }
    }
    # Mutation at exact inclusive stop (200) hits both GeneA and GeneB
    gene_dict, n_tracks = data_prep.create_track_dict(["200_A_G_SNV"], gff_info, ["gene"])
    assert set(gene_dict.keys()) == {"GeneA", "GeneB"}
    assert n_tracks == 2
    assert gene_dict["GeneA"][1] != gene_dict["GeneB"][1]


def test_reference_mismatch_hints_list_found_references(tmp_path):
    vcf = _write(
        tmp_path / "s1.vcf",
        """
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
NC_045512.2\t100\t.\tA\tG\t50\tPASS\tAF=0.8
""",
    )
    with pytest.raises(SystemExit, match=r"Found references: NC_045512\.2"):
        data_prep.extract_vcf_data([vcf], "NC_045512")

    gff = _write(
        tmp_path / "ref.gff3",
        """
##gff-version 3
##sequence-region NC_045512.2 1 29903
NC_045512.2\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=g1;Name=S
""",
    )
    with pytest.raises(SystemExit, match=r"Found references: NC_045512\.2"):
        data_prep.parse_gff3(gff, "NC_045512")
