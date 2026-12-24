# Label Studio: first use

For both annotators. Read the annotation guidelines (`guidelines.md`) first; this page only covers the tool. Label Studio runs on your own computer, and nothing you annotate leaves it.

## 1. Install (once, about 10 minutes)

You need Python 3.11. In PowerShell, from the repository folder:

```powershell
python -m venv .venv-ls
.venv-ls\Scripts\python -m pip install -r requirements-annotation.txt
```

The tool gets its own environment (`.venv-ls`), kept apart from the pipeline's `.venv`. The requirements file pins `sentry-sdk` below version 3, because Label Studio 1.23.2 does not start with version 3.

## 2. Start it

```powershell
.venv-ls\Scripts\python docs\annotation\start_label_studio.py
```

Wait for the line saying the server is running, then open **http://localhost:8080**. Leave the PowerShell window open while you work; press Ctrl+C in it to stop. The launcher turns off Label Studio's error reporting and usage analytics, which are on by default. Your work is saved in `data/label_studio/`.

The first time, click **Sign up** and create an account. It exists only on your computer; any email address will do.

## 3. Create the project (once)

1. **Create Project**. Name it `Phase 2 gold`.
2. **Labeling Setup** tab → **Custom template** → **Code**. Delete what is there, paste the whole of `docs/annotation/label_studio_config.xml`, and click **Save**.
3. **Data Import** tab → upload `data/processed/annotation/ls_tasks_shared.json` (50 sentences, G001–G050). Both annotators use this file: annotation is limited to these 50 (guidelines §9, reduced set, 2026-12-24). Do not import `ls_tasks_all.json` (210 sentences) unless you are told annotation is being extended.
4. **Settings → Annotation**: check that **Use predictions to prelabel tasks** is on and the model version is `label_drug_marker`. Both are set automatically when the file is imported (checked on 1.23.2); this is what pre-marks **[LABEL DRUG]** in every sentence.

**First-use check:** open the first sentence and confirm that it looks like §11 of the guidelines. You should see the header with the drug and section, grey context above and below, `[LABEL DRUG]` boxed in grey, and the attribute fields when you click a mention. Tell Kavinn about anything that differs.

## 4. Annotate one sentence

Open the tasks in order with **Label All Tasks**, starting at G001.

1. **Mentions.** Click a type (DRUG, DRUG_CLASS, TARGET, REACTION, CONDITION; or press 1–5), then drag over the exact words. Leave out trailing spaces and punctuation. Never use the grey LABEL_DRUG type.
2. **Relations.** Click the first mention (the subject, often `[LABEL DRUG]`), then click **Create relation** (the link icon in the region's panel on the right) and click the second mention. In the **Relations** list, open the new arrow and choose its type (CAUSES, INTERACTS_WITH, …). Check that the arrow points the right way (guidelines §5.1); there is a button to reverse it.
3. **Attributes.** Click the relation's **object** (the mention the arrow points to), and in the panel that opens set polarity, certainty and, for interactions, ddi_type and significance. Tick *uncertain* or *attribute_conflict* if needed, and add a note when you do.
4. **Question seed.** Below the text, answer *qa_seed*. If yes, choose single-hop or multi-hop, and optionally write the question.
5. **Submit.** Use **Update** to change a sentence you have already submitted. Use **Skip** only for an unreadable fragment, with a note in the sentence-note box.

The normalisation pass (*norm_id*) comes after all sentences have mentions and relations (guidelines §7).

## 5. Looking up identifiers (second pass)

- Drugs, classes, targets, conditions: open `data/processed/annotation/lookup_sheet.csv` in Excel, filter the **type** column and search the **name** column. Copy the **norm_id** value, e.g. `rxcui:11289`. Rows with **outside_prescribable** = True are withdrawn or non-US drugs (indinavir, Coumadin); they are valid identifiers.
- Reactions (and conditions that fall back to a reaction term) are searched from the pipeline environment:

  ```powershell
  .venv\Scripts\python -m src.extract.annotation_lookup search REACTION "qt prolong"
  ```

  It lists terms that contain every word you typed, then near matches. It does not know synonyms, so also try other wording ("hepatic" for "liver", British spellings such as "diarrhoea"). Write the result as `pt:<term>`, or `NONE` if nothing means the same thing.
- If two identifiers carry the same name (DrugCentral has some duplicates), take the first.

## 6. Export and hand in

When you finish a session: project page → **Export** → **JSON**. The browser saves the file to your Downloads folder; move it to `data/processed/annotation/exports/<your initials>_<YYYY-MM-DD>.json` (create the `exports` folder the first time). The export contains only sentences you have annotated, which is all a backup needs. Second annotator: send the file to Kavinn, and do not look at each other's work until both have finished the 50 shared sentences (guidelines §10).

## 7. If something goes wrong

| Problem | Fix |
|---|---|
| `TypeError: Unknown option 'send_default_pii'` at start-up | `sentry-sdk` 3 got installed: `.venv-ls\Scripts\python -m pip install "sentry-sdk<3"` |
| Port 8080 already in use | `$env:LS_PORT = "8081"`, then start again and open http://localhost:8081 |
| `[LABEL DRUG]` is not pre-marked | Settings → Annotation → turn on *Use predictions to prelabel tasks*, then reopen the sentence |
| Imported the wrong tasks file | Delete the tasks (select all → Delete tasks) and import the right file |
