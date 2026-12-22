"""Phase 1, step 6: DDIExtraction 2013 corpus -> sentence, entity and pair tables.

An evaluation benchmark only (Phase 2 scores extraction on it); nothing here goes into the graph.
Splits: train (Train/), test (Test/Test for DDI Extraction task/) and test_ner (Test/Test for DrugNER
task/, entity annotations only), each with DrugBank and MedLine documents.

Entity offsets are inclusive character spans ("45-52"); discontinuous mentions list several spans
separated by ";". Every span is checked against the sentence text. Interaction types keep the corpus
labels: mechanism, effect, advise (the corpus spelling of "advice") and int; negative pairs have
ddi = False and no type.

Outputs (data/processed/): ddi2013_sentences, ddi2013_entities, ddi2013_pairs (Parquet).
"""
from __future__ import annotations

import xml.etree.ElementTree as ET

import pandas as pd

from src.ingest.common import PROCESSED, RAW, get_logger, start_logging

log = get_logger("ddi2013")
ROOT = RAW / "ddi" / "DDICorpus-2013" / "DDICorpus"
SPLITS = {"train": ROOT / "Train", "test": ROOT / "Test" / "Test for DDI Extraction task",
          "test_ner": ROOT / "Test" / "Test for DrugNER task"}


def spans(offset: str) -> list[tuple[int, int]]:
    return [tuple(int(x) for x in part.split("-")) for part in offset.split(";")]


def main() -> None:
    sents, ents, pairs, n_bad = [], [], [], 0
    for split, folder in SPLITS.items():
        files = sorted(folder.glob("*/*.xml"))
        log.info("%s: %d XML files in %s", split, len(files), folder)
        for i, f in enumerate(files, 1):
            doc = ET.parse(f).getroot()
            collection = f.parent.name  # DrugBank or MedLine
            for s in doc.iter("sentence"):
                text = s.get("text")
                sents.append(dict(split=split, collection=collection, doc_id=doc.get("id"), sentence_id=s.get("id"),
                                  text=text))
                for e in s.iter("entity"):
                    sp = spans(e.get("charOffset"))
                    surface = " ".join(text[a:b + 1] for a, b in sp)
                    ok = surface == e.get("text") or "".join(text[a:b + 1] for a, b in sp) == e.get("text")
                    n_bad += not ok
                    ents.append(dict(split=split, collection=collection, doc_id=doc.get("id"),
                                     sentence_id=s.get("id"), entity_id=e.get("id"), char_offset=e.get("charOffset"),
                                     start=sp[0][0], end=sp[-1][1], n_spans=len(sp), discontinuous=len(sp) > 1,
                                     type=e.get("type"), text=e.get("text"), offset_text_match=ok))
                for p in s.iter("pair"):
                    ddi = p.get("ddi") == "true"
                    pairs.append(dict(split=split, collection=collection, doc_id=doc.get("id"),
                                      sentence_id=s.get("id"), pair_id=p.get("id"), e1=p.get("e1"), e2=p.get("e2"),
                                      ddi=ddi, type=p.get("type") if ddi else None))
            if i % 100 == 0 or i == len(files):
                log.info("  %s: parsed %d / %d documents", split, i, len(files))
    S, E, P = pd.DataFrame(sents), pd.DataFrame(ents), pd.DataFrame(pairs)
    for name, df in (("sentences", S), ("entities", E), ("pairs", P)):
        df.to_parquet(PROCESSED / f"ddi2013_{name}.parquet", index=False)
    log.info("entity spans not matching their text: %d of %d", n_bad, len(E))
    log.info("pairs with no type although ddi=true: %d", int((P.ddi & P.type.isna()).sum()))
    log.info("documents per split/collection: %s",
             S.drop_duplicates("doc_id").groupby(["split", "collection"]).size().to_dict())
    log.info("sentences per split/collection: %s", S.groupby(["split", "collection"]).size().to_dict())
    log.info("entities per split/type: %s", E.groupby(["split", "type"]).size().to_dict())
    log.info("discontinuous entities: %s", E[E.discontinuous].groupby("split").size().to_dict())
    log.info("pairs per split: %s", P.groupby("split").size().to_dict())
    log.info("positive pairs per split/type: %s", P[P.ddi].groupby(["split", "type"]).size().to_dict())
    log.info("pairs per split/collection/ddi: %s", P.groupby(["split", "collection", "ddi"]).size().to_dict())


if __name__ == "__main__":
    start_logging(log)
    main()
