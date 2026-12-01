import csv
from pathlib import Path
import subprocess
import sys


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "filter_variant_quality.py"


def apply_filter(tmp_path, text):
    source = tmp_path / "input.vcf"
    output = tmp_path / "out.vcf"
    report = tmp_path / "quality.tsv"
    source.write_text(text)
    subprocess.run(
        [sys.executable, str(SCRIPT), "--vcf", str(source), "--sample-name", "CASE",
         "--out-vcf", str(output), "--report", str(report)],
        check=True,
    )
    with report.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return output.read_text(), rows


def test_gatk_quality_filter_retains_rows_and_separates_site_genotype_and_review(tmp_path):
    source = (
        '##fileformat=VCFv4.2\n'
        '##GATKCommandLine=<ID=HaplotypeCaller,Version="4.3">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCONTROL\tCASE\n'
        '1\t1\t.\tA\tC\t90\tExisting\tQD=1;MQ=38;FS=70;SOR=4;MQRankSum=-13;'
        'ReadPosRankSum=-9;BaseQRankSum=-3.1\tGT:DP:AD:GQ\t0/0:50:50,0:99\t0/1:15:12,3:10\n'
        '1\t2\t.\tA\tAC\t90\t.\tQD=4;MQ=38;FS=70;SOR=4;ReadPosRankSum=-21'
        '\tGT:DP:AD:GQ\t0/0:50:50,0:99\t0/1:30:15,15:99\n'
        '1\t3\t.\tA\tT\t90\t.\tQD=4;MQ=55;FS=0;SOR=1;MQRankSum=-1;'
        'ReadPosRankSum=0;BaseQRankSum=-3\tGT:DP:AD:GQ\t0/0:50:50,0:99\t0/1:100:95,5:99\n'
        '1\t4\t.\tA\tT\t90\t.\t.\tGT\t0/0\t./.\n'
        '1\t5\t.\tA\tT\t90\t.\tQD=4;MQ=55;FS=0;SOR=1;MQRankSum=0;ReadPosRankSum=0;BaseQRankSum=0'
        '\tGT:DP:AD:GQ\t0/0:50:50,0:99\t0/1:100:20,80:99\n'
        '1\t6\t.\tA\tT\t90\t.\tQD=4;MQ=55;FS=0;SOR=1;MQRankSum=0;ReadPosRankSum=0;BaseQRankSum=0'
        '\tGT:DP:AD:GQ\t0/0:50:50,0:99\t0/1:100:75,25:99\n'
        '1\t7\t.\tA\tT\t90\t.\tQD=4;MQ=55;FS=0;SOR=1;MQRankSum=0;ReadPosRankSum=0;BaseQRankSum=0'
        '\tGT:DP:AD:GQ\t0/0:50:50,0:99\t0/1:100:25,75:99\n'
    )
    output, rows = apply_filter(tmp_path, source)
    snv, indel, low_fraction, missing, high_fraction, exactly_25, exactly_75 = rows
    assert snv["FILTER"].split(";") == [
        "Existing", "QC_LOW_QD", "QC_HIGH_FS", "QC_HIGH_SOR", "QC_LOW_MQ",
        "QC_LOW_MQ_RANK_SUM", "QC_READ_END_BIAS", "QC_LOW_BASEQ_RANK_SUM",
    ]
    assert snv["FT"] == "QC_LOW_DP;QC_LOW_GQ;QC_LOW_ALT_DEPTH;QC_LOW_AF"
    assert (snv["RD"], snv["AD"]) == ("12", "3")
    assert "0/0:50:50,0:99:.:." in output
    assert indel["FILTER"] == "QC_READ_END_BIAS"
    assert indel["MissingSiteMetrics"] == "BaseQRankSum"
    assert low_fraction["QC_Status"] == "FLAGGED"
    assert low_fraction["FILTER"] == "PASS"
    assert low_fraction["FT"] == "QC_LOW_AF"
    assert low_fraction["QC_REVIEW"] == "."
    assert "0/1:100:95,5:99:QC_LOW_AF:." in output
    assert missing["QC_Status"] == "INCOMPLETE"
    assert missing["FILTER"] == "."
    assert missing["MissingSampleMetrics"] == "GT"
    assert high_fraction["QC_Status"] == "REVIEW"
    assert high_fraction["FILTER"] == high_fraction["FT"] == "PASS"
    assert high_fraction["QC_REVIEW"] == "QC_ALLELE_BALANCE_OUTLIER"
    for boundary in (exactly_25, exactly_75):
        assert boundary["FT"] == "PASS"
        assert boundary["QC_REVIEW"] == "."


def test_mutect_vcf_is_not_filtered_with_germline_thresholds(tmp_path):
    source = (
        '##fileformat=VCFv4.2\n'
        '##GATKCommandLine=<ID=Mutect2,Version="4.3">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCASE\n'
        '1\t1\t.\tA\tC\t90\t.\tQD=1;BaseQRankSum=-8\tGT:DP:AD\t0/1:14:11,3\n'
    )
    output, rows = apply_filter(tmp_path, source)
    assert output == source
    assert rows[0]["QC_Status"] == "NOT_APPLICABLE"
