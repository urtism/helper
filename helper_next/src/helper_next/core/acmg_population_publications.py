"""Offline checks of published CSpec HTML when the current JSON is reopened."""
from hashlib import sha256
from html import unescape
from html.parser import HTMLParser
import re

from helper_next.core.acmg_digest import digest


class PublishedHTML(HTMLParser):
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
        return node if isinstance(node, str) else " ".join(PublishedHTML.text(child) for child in node["children"])

    def nodes(self, node=None):
        node = self.root if node is None else node
        yield node
        for child in node["children"]:
            if isinstance(child, dict):
                yield from self.nodes(child)


def normalized(text):
    text = re.sub(r"\[([^]]+)\]\([^)]+\)", r"\1", text)
    text = re.sub(r"</?[A-Za-z][^>]*>", " ", text)
    return " ".join(unescape(text).replace("\\", "").replace("*", "").replace("_", "").split())


def verify(entry, html, history):
    """Require published version/date/DOI, exact population text and context IDs."""
    page, versions = PublishedHTML(html.decode()), PublishedHTML(history.decode())
    url = entry["source"]
    rows = [node for node in versions.nodes() if node["tag"] == "div"
            and {"row", "version"} <= set(node["attrs"].get("class", "").split())
            and any(child["attrs"].get("href") == url for child in versions.nodes(node))]
    if len(rows) != 1:
        raise ValueError("Versione pubblicata CSpec non verificata: " + entry["id"])
    row_text = versions.text(rows[0])
    date = re.search(r"\b(\d{1,2})/(\d{1,2})/(\d{4})\b", row_text)
    if not date or not entry.get("doi") or entry["doi"] not in row_text:
        raise ValueError("Data/DOI della pubblicazione non verificati")
    full = normalized(page.text(page.root))
    if entry["doi"] not in full or "Version " + entry["version"] not in full:
        raise ValueError("Versione/DOI del documento non verificati")
    panels = [normalized(page.text(node)) for node in page.nodes()
              if 'gene-disease-info' in node['attrs'].get('class', '').split()]
    for context in entry["contexts"]:
        candidates = [text for text in panels if '(' + context['gene'] + ')' in text and '(' + context['disease'] + ')' in text]
        if len(candidates) != 1:
            raise ValueError("Contesto pubblicato non verificato")
        tail = candidates[0].split('(' + context['disease'] + ')', 1)[1].split('MONDO:', 1)[0]
        if any(normalized(mode) not in tail for mode in context['source_inheritance']):
            raise ValueError("Ereditarietà del contesto pubblicato non verificata")
    for instruction in entry["instructions"]:
        for field in ("instructionsToUse", "additionalComments"):
            if instruction.get(field) and normalized(instruction[field]) not in full:
                raise ValueError("Istruzioni pubblicate diverse dal catalogo: " + entry["id"])
    excerpts = []
    for code in entry["codes"]:
        prefix = code["label"] + code["strengthDescriptor"].replace(" ", "") + "html-"
        nodes = [node for node in page.nodes() if node["attrs"].get("id", "").startswith(prefix)]
        texts = [normalized(page.text(node)) for node in nodes]
        if texts != [normalized(code["text"])]:
            raise ValueError("Testo pubblicato diverso dal catalogo: " + entry["id"] + " " + code["label"])
        excerpts.append(dict(code=code["label"], strength=code["strengthDescriptor"], text=texts[0]))
    proof = dict(document=entry["id"], version=entry["version"], source=url, doi=entry["doi"],
        released_on=f"{int(date[3]):04}-{int(date[1]):02}-{int(date[2]):02}",
        html_sha256=sha256(html).hexdigest(), history_sha256=sha256(history).hexdigest(),
        catalog_population_digest=entry["population_digest"], excerpts=excerpts,
        contexts=[{key:context[key] for key in ('gene','disease','inheritance','source_inheritance')} for context in entry['contexts']])
    proof["digest"] = digest(proof)["value"]
    return proof
