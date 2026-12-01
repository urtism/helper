"""Build reviewed Lynch population profiles from published CSpec HTML, offline.

Supply --documents containing GN115-2.0.html / GN115-versions.html, etc.
No runtime download, numerical extraction from prose, or current-state override.
"""
import argparse
from hashlib import sha256
from html.parser import HTMLParser
import json
from pathlib import Path

from helper_next.core.acmg_digest import digest
from helper_next.core.acmg_population_import import write_json
from helper_next.core.acmg_population_rules import validate


SPECIFICATIONS = (
    ("GN115", "MLH1", "HGNC:7127", "MONDO:0012249", .001, .0001, "10.5281/zenodo.21434431"),
    ("GN137", "MSH2", "HGNC:7325", "MONDO:0007356", .001, .0001, "10.5281/zenodo.21434717"),
    ("GN138", "MSH6", "HGNC:7329", "MONDO:0005835", .0022, .00022, "10.5281/zenodo.21434726"),
    ("GN139", "PMS2", "HGNC:9122", "MONDO:0013699", .0028, .00028, "10.5281/zenodo.21434731"),
)


class PublishedHTML(HTMLParser):
    """Keep text and attributes in document order; only used during import."""
    def __init__(self, text):
        super().__init__(convert_charrefs=True)
        self.root = dict(tag="root", attrs={}, children=[])
        self.stack = [self.root]
        self.feed(text)

    def handle_starttag(self, tag, attrs):
        node = dict(tag=tag, attrs=dict(attrs), children=[])
        self.stack[-1]["children"].append(node)
        if tag not in {"area", "base", "br", "col", "embed", "hr", "img", "input", "link", "meta", "param", "source", "track", "wbr"}:
            self.stack.append(node)

    def handle_endtag(self, tag):
        for i in range(len(self.stack) - 1, 0, -1):
            if self.stack[i]["tag"] == tag:
                del self.stack[i:]
                break

    def handle_data(self, data):
        self.stack[-1]["children"].append(data)

    @staticmethod
    def text(node):
        if isinstance(node, str):
            return node
        return " ".join(PublishedHTML.text(child) for child in node["children"])

    def nodes(self, node=None):
        node = self.root if node is None else node
        yield node
        for child in node["children"]:
            if isinstance(child, dict):
                yield from self.nodes(child)


def build(documents, imported_on):
    sources, profiles = [], []
    for namespace, symbol, gene, disease, ba1, bs1, doi in SPECIFICATIONS:
        raw = (documents / f"{namespace}-2.0.html").read_bytes()
        history = (documents / f"{namespace}-versions.html").read_bytes()
        page, versions = PublishedHTML(raw.decode()), PublishedHTML(history.decode())
        url = f"https://cspec.genome.network/cspec/ui/svi/doc/{namespace}?version=2.0"
        release_rows = [n for n in versions.nodes() if n["tag"] == "div"
                        and {"row", "version"} <= set(n["attrs"].get("class", "").split())
                        and any(a["attrs"].get("href") == url for a in versions.nodes(n))]
        if len(release_rows) != 1 or "3/5/2026" not in versions.text(release_rows[0]) or doi not in versions.text(release_rows[0]):
            raise ValueError(f"Versione pubblicata/data/DOI non verificati: {namespace}")
        text = " ".join(page.text(page.root).split())
        if not all(value in text for value in (gene, disease, symbol, "Autosomal dominant inheritance", "Version 2.0", doi)):
            raise ValueError(f"Contesto pubblicato non verificato: {namespace}")
        expected = {
            "BA1": f"GnomAD v4 Grpmax filtering allele frequency ≥ {ba1} ({ba1 * 100:g}%) and variant is excluded as founder pathogenic variant.",
            "BS1": f"GnomAD v4 Grpmax filtering allele frequency ≥ {bs1} and < {ba1} ({bs1 * 100:g}-{ba1 * 100:g}%) and variant is excluded as founder pathogenic variant.",
            "PM2": "Absent/extremely rare allele frequency <0.00002 (<1 in 50,000 alleles ) in gnomAD v4 dataset",
        }
        excerpts = {}
        for code, strength in (("BA1", "StandAlone"), ("BS1", "Strong"), ("PM2", "Supporting")):
            nodes = [n for n in page.nodes() if n["attrs"].get("id", "").startswith(code + strength + "html-")]
            found = [" ".join(page.text(n).split()) for n in nodes]
            if found != [expected[code]]:
                raise ValueError(f"Testo pubblicato modificato: rivedere {namespace} {code}: {found}")
            excerpts[code] = found[0]
        source = dict(id=namespace, version="2.0", source=url, doi=doi, released_on="2026-03-05",
                      history_url=f"https://cspec.genome.network/cspec/ui/svi/doc/{namespace}/versions",
                      html_sha256=sha256(raw).hexdigest(), history_sha256=sha256(history).hexdigest(),
                      gene=gene, symbol=symbol, disease=disease, inheritance="AUTOSOMAL_DOMINANT", excerpts=excerpts)
        source["population_digest"] = digest(source)["value"]
        sources.append(source)
        criteria = {
            "BA1": dict(threshold=ba1, operator=">=", metric="FAF95", minimum_an=1,
                        strength="STAND_ALONE", exceptions_reviewed=True, requires_founder_exclusion=True),
            "BS1": dict(threshold=bs1, operator=">=", maximum_threshold=ba1, maximum_operator="<",
                        metric="FAF95", minimum_an=1, strength="STRONG", requires_founder_exclusion=True),
            "PM2": dict(threshold=.00002, operator="<", metric="AF_GLOBAL", minimum_an=1, strength="SUPPORTING",
                        population_selection="HIGHEST_DATASET_TOTAL_AF", covered_absence_policy="helper-covered-absence-v1"),
        }
        profiles.append(validate(dict(id=f"cspec-{namespace}-published-2.0-lynch", label=f"{symbol} · Lynch",
            gene=gene, disease=disease, inheritance="AUTOSOMAL_DOMINANT", validated=True, policy_type="VCEP",
            version="2.0", source=url, gnomad_releases=["4.1.1"], criteria=criteria,
            parameters=dict(cspec_id=namespace, doi=doi, source_digest=source["population_digest"],
                source_basis="PUBLISHED_VERSION_HTML", released_on="2026-03-05", imported_on=imported_on,
                minimum_an_policy="No additional HELPER minimum AN: require valid positive AN, coherent AC/AN/AF and passing source quality. InSiGHT does not specify a numerical minimum AN.",
                pm2_population_policy="Local HELPER policy: highest evaluable total AF across exomes, genomes and Joint; ancestry exceedances are warnings. The published InSiGHT PM2 text does not explicitly select global AF or ancestry maximum.",
                pm2_absence_policy="InSiGHT permits absence in gnomAD v4. HELPER verifies the exact allele and locus coverage in an independent cohort.",
                transcription_review="Published v2.0, absence or exact AF <1/50000 for PM2; Joint Grpmax FAF95 with gene-specific BA1/BS1 band; founder exclusion requires an explicit allele/context review. CMMRD AR and EPCAM are not inferred."))))
    return dict(schema_version=1, imported_on=imported_on, sources=sources,
                sources_digest=digest(sources)["value"], profiles=profiles)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--documents", type=Path, required=True)
    parser.add_argument("--imported-on", required=True)
    parser.add_argument("--output", type=Path, default=Path("helper_next/src/helper_next/core/resources/acmg_population_lynch.json"))
    args = parser.parse_args()
    write_json(args.output, build(args.documents, args.imported_on))
    print("4 published Lynch population profiles compiled")
