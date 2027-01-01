"""The Phase 6 gold-question validator (src/eval/gold_tool.py) catches rule breaks and passes valid rows.

Runs on a scratch copy of the writing sheets, never on the real ones. Needs the drawn sheets
(python -m src.eval.gold_draw) and the processed lookup vocabularies; skipped when the sheets are absent.
"""
from __future__ import annotations

import json
import shutil

import pytest

from src.eval import gold_tool as G


@pytest.fixture()
def scratch(tmp_path, monkeypatch):
    if not (G.SHEETS / "label_single.csv").exists():
        pytest.skip("writing sheets not drawn (python -m src.eval.gold_draw)")
    shutil.copytree(G.SHEETS, tmp_path / "sheets")
    monkeypatch.setattr(G, "SHEETS", tmp_path / "sheets")
    monkeypatch.setattr(G, "CALLS", tmp_path / "calls.jsonl")
    return tmp_path


def test_validator(scratch, capsys):
    d = G.sheet("label_single")
    cols = ["decision", "question", "family", "subject_id", "object_id", "polarity", "subject_text", "object_text"]
    d.loc[0, cols] = ["accept", "Does sulindac raise the risk of stomach bleeding?", "adverse_reaction",
                      "rxcui:10237", "pt:Gastrointestinal haemorrhage", "affirmed", "sulindac", "GI bleeding"]
    d.loc[2, ["decision", "skip_reason"]] = ["skip", "no_fact"]          # LS-002 left undecided
    d.loc[3, cols[:6]] = ["accept", "bad", "interaction", "rxcui:999999999", "pt:Nonexistent term", "maybe"]
    d.to_csv(G.SHEETS / "label_single.csv", index=False, encoding="utf-8-sig")

    G.cmd_members("strong CYP3A4 inhibitor", "LM-001")
    call = json.loads(G.CALLS.read_text(encoding="utf-8").splitlines()[-1])
    m = G.sheet("label_multi")
    m.loc[0, ["decision", "question", "family", "subject_id", "object_id", "polarity", "member_phrase", "member_rank",
              "member_id", "second_sent_id"]] = [
        "accept", "Can itraconazole be given with vilazodone?", "interaction", "rxcui:1086769", "rxcui:28031",
        "affirmed", "strong CYP3A4 inhibitor", "2", "rxcui:28031", call["candidates"][1]["sent_id"]]
    m.to_csv(G.SHEETS / "label_multi.csv", index=False, encoding="utf-8-sig")
    capsys.readouterr()

    assert G.cmd_validate() == 1
    out = capsys.readouterr().out
    errors = [l for l in out.splitlines() if l.startswith("ERROR")]
    assert any("LS-002" in e and "undecided" in e for e in errors)
    for msg in ["not ending in '?'", "rxcui:999999999", "Nonexistent term", "should start with", "polarity"]:
        assert any("LS-004" in e and msg in e for e in errors), msg
    assert not any("LS-001" in e or "LM-001" in e for e in errors), errors
    assert len(errors) == 6

    # a second sentence that is not the logged one is refused
    m.loc[0, "second_sent_id"] = call["candidates"][0]["sent_id"]
    m.to_csv(G.SHEETS / "label_multi.csv", index=False, encoding="utf-8-sig")
    G.cmd_validate()
    assert "second_sent_id must be sentence [2]" in capsys.readouterr().out
