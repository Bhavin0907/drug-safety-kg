"""Phase 2, step 2.3a: scispaCy NER spans over the label units (recall check for the dictionaries).

Runs ONLY in the separate NER environment (requirements-ner.txt), because scispaCy 0.6.2 needs
numpy < 2 and the pipeline environment needs numpy >= 2:
    .venv-ner\\Scripts\\python -m src.extract.ner_spans

Model: en_ner_bc5cdr_md 0.5.4, trained on the BioCreative V CDR corpus; it marks CHEMICAL and DISEASE
spans and nothing else (no normalisation, no relations). The tagger, attribute ruler, lemmatizer and
parser are disabled: NER uses only tok2vec, and a check on 5,000 label sentences gave identical spans
with and without them.

Input: data/processed/label_sentences.parquet (units of kind sentence and heading; titles skipped).
Output: data/processed/ner_spans.parquet, one row per entity: sent_id, spl_id, section, kind,
span_start/span_end (offsets into the unit text), section_start/section_end (offsets into the stored
section text), text, ner_label, ner_model, spacy_version, scispacy_version.
Log: logs/ner_spans.log (progress every 100 labels).

    .venv-ner\\Scripts\\python -m src.extract.ner_spans --ddi
runs the same model over the DDIExtraction 2013 test sentences (splits test_ner and test) for the
step 2.7 detection score, writing data/processed/ddi2013_ner_spans.parquet (sentence_id, split,
collection, span_start, span_end, text, ner_label, ner_model) and logs/ner_spans_ddi.log; the
label outputs are not touched.
"""
from __future__ import annotations

import warnings

import pandas as pd
import scispacy
import spacy

from src.ingest.common import PROCESSED, get_logger, start_logging

log = get_logger("ner_spans")
MODEL = "en_ner_bc5cdr_md"
DISABLE = ["tagger", "attribute_ruler", "lemmatizer", "parser"]


def main() -> None:
    start_logging(log)
    warnings.filterwarnings("ignore", category=FutureWarning)
    nlp = spacy.load(MODEL, disable=DISABLE)
    model = f"{MODEL} {nlp.meta['version']}"
    log.info("model %s (spaCy %s, scispaCy %s); active components %s", model, spacy.__version__,
             scispacy.__version__, nlp.pipe_names)
    u = pd.read_parquet(PROCESSED / "label_sentences.parquet",
                        columns=["sent_id", "spl_id", "section", "kind", "char_start", "text"])
    u = u[u.kind.isin(["sentence", "heading"])]
    labels = u.spl_id.drop_duplicates().tolist()
    log.info("units: %d (%s) in %d labels", len(u), u.kind.value_counts().to_dict(), len(labels))
    rows = []
    for i, (spl, g) in enumerate(u.groupby("spl_id", sort=True), 1):
        for r, doc in zip(g.itertuples(index=False), nlp.pipe(g.text.tolist(), batch_size=256)):
            for e in doc.ents:
                rows.append((r.sent_id, r.spl_id, r.section, r.kind, e.start_char, e.end_char,
                             r.char_start + e.start_char, r.char_start + e.end_char, e.text, e.label_))
        if i % 100 == 0 or i == len(labels):
            log.info("labels: %d / %d processed; %d entities so far", i, len(labels), len(rows))
    out = pd.DataFrame(rows, columns=["sent_id", "spl_id", "section", "kind", "span_start", "span_end",
                                      "section_start", "section_end", "text", "ner_label"])
    out = out.assign(ner_model=model, spacy_version=spacy.__version__, scispacy_version=scispacy.__version__)
    chk = out.merge(u[["sent_id", "text"]].rename(columns={"text": "unit"}), on="sent_id")
    bad = sum(t != s[a:b] for t, s, a, b in zip(chk.text, chk.unit, chk.span_start, chk.span_end))
    if bad:
        raise SystemExit(f"{bad} NER spans do not match their unit text")
    out.to_parquet(PROCESSED / "ner_spans.parquet", index=False)
    log.info("entities: %d (%s); units with >=1 entity: %d of %d; offsets checked, 0 mismatches",
             len(out), out.ner_label.value_counts().to_dict(), out.sent_id.nunique(), len(u))
    log.info("by section: %s", out.groupby(["section", "ner_label"]).size().unstack(fill_value=0).to_dict("index"))


def ddi() -> None:
    log = get_logger("ner_spans_ddi")  # own log file: logs/ner_spans.log belongs to the label run
    start_logging(log)
    warnings.filterwarnings("ignore", category=FutureWarning)
    nlp = spacy.load(MODEL, disable=DISABLE)
    model = f"{MODEL} {nlp.meta['version']}"
    u = pd.read_parquet(PROCESSED / "ddi2013_sentences.parquet")
    u = u[u.split.isin(["test_ner", "test"])]
    rows = []
    for r, doc in zip(u.itertuples(index=False), nlp.pipe(u.text.tolist(), batch_size=256)):
        for e in doc.ents:
            rows.append((r.sentence_id, r.split, r.collection, e.start_char, e.end_char, e.text, e.label_))
    out = pd.DataFrame(rows, columns=["sentence_id", "split", "collection", "span_start", "span_end", "text",
                                      "ner_label"]).assign(ner_model=model)
    out.to_parquet(PROCESSED / "ddi2013_ner_spans.parquet", index=False)
    log.info("DDIExtraction 2013 test sentences: %d; entities %d (%s)", len(u), len(out),
             out.ner_label.value_counts().to_dict())


if __name__ == "__main__":
    import sys
    ddi() if "--ddi" in sys.argv[1:] else main()
