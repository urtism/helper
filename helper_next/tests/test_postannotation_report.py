import gzip
import subprocess
import sys
from pathlib import Path

import pytest


EXTRACTOR = Path(__file__).resolve().parents[2] / "scripts" / "postannotation_report.py"


@pytest.mark.parametrize(("info_tag", "filter_only_case"), [("ANN", False), ("CSQ", True)])
def test_report_extracts_format_and_legacy_annotation_from_sample_vcf(tmp_path, info_tag, filter_only_case):
    vcf = tmp_path / "variants.vcf.gz"
    tags = tmp_path / "tags.list"
    transcripts = tmp_path / "transcripts.list"
    report = tmp_path / "S1.annotated.tsv"
    tags.write_text("Consequence\nFeature\n#CANONICAL\nHGVSc\nAF\nSIFT4G\n")
    transcripts.write_text("PANEL\n")
    format_header = '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    format_header += '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    format_header += '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n'
    annotation_header = (
        f'##INFO=<ID={info_tag},Number=.,Type=String,Description="Format: '
        'Allele|Consequence|IMPACT|Feature|CANONICAL|HGVSc|AF|SIFT4G_score|SIFT4G_pred">\n'
    )
    with gzip.open(vcf, "wt") as handle:
        handle.write(
            "##fileformat=VCFv4.2\n"
            + (format_header if filter_only_case else "")
            + annotation_header
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tOTHER\tS-1\n"
            + f"1\t1\trs1\tA\tT\t30\tPASS\t{info_tag}="
            "T|missense|LOW|PANEL.1||c.1A>T|0.1|0.4|T,"
            "T|stop|HIGH|CANON.1|YES|c.2A>T|0.2|0.3|T,"
            "T|splice|MODERATE|PANEL.2||c.3A>T|0.3|0.3&0.1|T&D;"
            "AN=4;BQ=28;MQ=57.6\tGT:DP:AD\t0/0:40:40,0\t0/1:20:13,7\n"
            + f"1\t2\t.\tA\tC\t30\tPASS\t{info_tag}=C|intergenic|MODIFIER|OTHER.1|||||"
            ";BaseQRankSum=-0.31;MQRankSum=0.25\tGT\t0/0\t0/1\n"
            "1\t3\t.\tA\tG\t30\tPASS\tAN=4\tGT\t0/0\t0/1\n"
        )
    command = [
        sys.executable, str(EXTRACTOR), "--vcf", str(vcf), "--sample-name", "S_1",
        "--tags-file", str(tags), "--transcripts-file", str(transcripts), "--out", str(report),
    ]
    if filter_only_case:
        command.append("--only-case-filter")
    subprocess.run(command, check=True)

    header = (
        "CHROM\tPOS\tID\tREF\tALT\tFILTER\tGT\tDP\tRD\tAD\tBasequal\tMapQ"
        "\tConsequence\tFeature\tHGVSc\t1000G_AF\tSIFT4G"
    )
    if filter_only_case:
        expected = [
            header,
            "1\t1\tS_1\tA\tT\tPASS\t0/1\t20\t13\t7\t28\t57.6\tmissense\tPANEL.1\tc.1A>T\t0.1\ttolerated(0.4)",
        ]
    else:
        expected = [
            header,
            "1\t1\tS_1\tA\tT\tPASS\t0/1\t20\t13\t7\t28\t57.6\tsplice\tPANEL.2\tc.3A>T\t0.3\tdeleterious(0.1)",
            "1\t2\tS_1\tA\tC\tPASS\t0/1\t.\t.\t.\t.\t.\tintergenic\tOTHER.1\t.\t.\t.",
        ]
    assert report.read_text().splitlines() == expected


@pytest.mark.parametrize(("ad_number", "sample_depths"), [("R", "9:9,3,7"), ("A", "9:3,7"), ("A", "9:.")])
def test_report_preserves_alternate_depth_order_and_prefers_sample_qualities(tmp_path, ad_number, sample_depths):
    vcf = tmp_path / "example.vcf"
    tags = tmp_path / "tags.list"
    report = tmp_path / "example.tsv"
    tags.write_text("Consequence\n")
    vcf.write_text(
        '##FORMAT=<ID=RD,Number=1,Type=Integer,Description="Reference depth">\n'
        f'##FORMAT=<ID=AD,Number={ad_number},Type=Integer,Description="Allelic depths">\n'
        '##FORMAT=<ID=AO,Number=A,Type=Integer,Description="Alternate depths">\n'
        '##FORMAT=<ID=Basequal,Number=1,Type=Integer,Description="Base quality">\n'
        '##FORMAT=<ID=MapQ,Number=1,Type=Integer,Description="Mapping quality">\n'
        '##INFO=<ID=ANN,Number=.,Type=String,Description="Format: Allele|Consequence">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
        '1\t1\t.\tA\tC,T\t90\tPASS\tANN=C|intron_variant;BQ=20;MQ=50\tRD:AD:AO:Basequal:MapQ'
        f'\t{sample_depths}:3,7:28:57\n'
    )
    subprocess.run(
        [sys.executable, str(EXTRACTOR), "--vcf", str(vcf), "--sample-name", "S1",
         "--tags-file", str(tags), "--out", str(report)],
        check=True,
    )
    header, row = [line.split("\t") for line in report.read_text().splitlines()]
    values = dict(zip(header, row))
    assert len(header) == len(set(header))
    assert {name: values[name] for name in ("RD", "AD", "Basequal", "MapQ")} == {
        "RD": "9", "AD": "3,7", "Basequal": "28", "MapQ": "57",
    }


def test_feature_catalogue_selects_and_orders_fields_from_distinct_sources(tmp_path):
    vcf = tmp_path / "example.vcf"
    catalogue = tmp_path / "features.tsv"
    report = tmp_path / "example.tsv"
    vcf.write_text(
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Sample depth">\n'
        '##FORMAT=<ID=RGQ,Number=1,Type=Integer,Description="Reference genotype quality">\n'
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|HGVSc">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
        '1\t1\trs1\tA\tC\t90\tPASS\tCSQ=C|c.1A>C;DP=40;DB\tDP:AD:RGQ\t21:14,7:45\n'
    )
    fields = (
        "feature\tstatus\tcaller\tdescription\tsource\n"
        "SiteDepth\tenabled\tGATK\tSite depth\tINFO/DP\n"
        "RGQ\tdisabled\tGATK\tReference genotype quality\tFORMAT/RGQ\n"
        "Change\tenabled\tVEP\tTranscript change\tANN/HGVSc\n"
        "SampleDepth\tenabled\tGATK\tSample depth\tFORMAT/DP\n"
        "ALTReads\tenabled\tGATK\tAlternate reads\tMETRIC/AD\n"
        "Identity\tenabled\tGATK\tVariant ID\tVCF/VCF_ID\n"
        "InDbSNP\tenabled\tGATK\tFlag\tINFO/DB\n"
        "Optional\tenabled\tVEP\tMissing field\tANN/SIFT\n"
    )
    catalogue.write_text(fields)
    command = [
        sys.executable, str(EXTRACTOR), "--vcf", str(vcf), "--sample-name", "S1",
        "--features-file", str(catalogue), "--out", str(report),
    ]
    subprocess.run(command, check=True)
    assert report.read_text().splitlines() == [
        "SiteDepth\tChange\tSampleDepth\tALTReads\tIdentity\tInDbSNP\tOptional",
        "40\tc.1A>C\t21\t7\trs1\t1\t.",
    ]

    catalogue.write_text(fields.replace("RGQ\tdisabled", "RGQ\tenabled"))
    subprocess.run(command, check=True)
    assert report.read_text().splitlines() == [
        "SiteDepth\tRGQ\tChange\tSampleDepth\tALTReads\tIdentity\tInDbSNP\tOptional",
        "40\t45\tc.1A>C\t21\t7\trs1\t1\t.",
    ]
