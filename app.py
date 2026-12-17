import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    from pathlib import Path

    root = Path(__file__).resolve().parent
    return mo, root


@app.cell
def _(mo, root):
    from src.workbench_view import load_tables

    tables = load_tables(root)
    missing = tables["missing"]
    mo.stop(
        bool(missing),
        mo.callout(
            "Tables are missing. From the repo root run: python scripts/run_workbench.py",
            kind="warn",
        ),
    )
    return (tables,)


@app.cell
def _(mo):
    sample = mo.ui.dropdown(["Brass", "Polymer", "Wire"], value="Brass", label="Sample")
    query = mo.ui.text(value="Cu-rich high relief", label="Feature query")
    mo.vstack([
        mo.md("# Coral-QD"),
        mo.md(
            "One sample at a time. Heights are comparative measurements. "
            "Registration reports the measured shift and its uncertainty."
        ),
        mo.hstack([sample, query]),
    ])
    return query, sample


@app.cell
def _(mo, sample, tables):
    from src.workbench_view import sample_view

    view = sample_view(sample.value, tables)
    blocks = []
    for slot in view["pictures"]:
        parts = [mo.md(f"**{slot['title']}.** {slot['caption']}")]
        if slot["png"] is not None:
            parts.append(mo.image(src=slot["png"], width=280))
        else:
            parts.append(mo.md(slot["absent"]))
        blocks.append(mo.vstack(parts))
    gallery = mo.vstack([
        mo.hstack([blocks[0], blocks[1]], justify="start"),
        mo.hstack([blocks[2], blocks[3]], justify="start"),
    ])
    panel = mo.hstack([gallery, mo.md(view["beside"])], justify="start")
    return panel, view


@app.cell
def _(mo, panel, query, root, tables, view):
    import pandas as pd
    from src.correlative_planner import apply_query

    records = tables["features"].to_dict("records")
    for row in records:
        relief = row.get("relief_nm")
        if relief is None or relief != relief:
            row["relief_nm"] = None
    hits = [row for row in apply_query(records, query.value) if row.get("sample") == view["sample"]]
    if hits:
        hit_frame = pd.DataFrame(hits)
        keep = [
            c for c in ("rank", "channels", "kind", "material", "relief_nm", "confidence", "scene", "sample")
            if c in hit_frame.columns
        ]
        hit_table = mo.ui.table(hit_frame[keep], page_size=6)
    else:
        hit_table = mo.md("No feature matches that query.")

    def chart(filename, sentence):
        path = root / "outputs" / "figures" / filename
        parts = [mo.md(sentence)]
        if path.is_file():
            parts.append(mo.image(src=str(path)))
        else:
            parts.append(mo.md(f"Chart file `outputs/figures/{filename}` is not in this checkout."))
        return mo.vstack(parts)

    rows = [
        panel,
        chart(
            "height_rmse.png",
            "Hold-out RMSE against AFM for each height method. "
            "The annular integral is the comparative BSD height.",
        ),
        mo.md(view["qc_line"]),
        mo.md("## QC failures"),
    ]
    if view["failures"].empty:
        rows.append(mo.md(view["failure_note"]))
    else:
        rows.append(mo.ui.table(view["failures"], page_size=6))
    rows.append(chart(
        "qc_status.png",
        "Channel counts by sample and QC status: pass, warn, quarantine, and fail.",
    ))
    rows += [
        mo.md("## Unregistered 15 kV polymer frame"),
        mo.md(view["unregistered_note"]),
        mo.ui.table(view["unregistered"], page_size=4),
        mo.md("## Ranked 20 um tiles"),
        mo.md(
            "These rows are the top ranked 20 x 20 um tiles from `outputs/planner/next_rois.csv`. "
            "They recommend where a slower, higher-resolution AFM measurement is most useful, "
            "moving from a broad survey to a targeted scan."
        ),
        mo.ui.table(view["tiles"], page_size=8),
        mo.md("## Ranked features"),
        mo.md(
            "These rows come from `outputs/planner/features.csv`. Rank is inside the scene. "
            "Rank 1 is the feature to inspect first. The channels column is the evidence for that conclusion."
        ),
        mo.ui.table(view["features"], page_size=8),
        mo.md("## Feature query"),
        mo.md(
            "The box at the top filters `outputs/planner/features.csv` for the sample on screen. "
            "The filter uses deterministic rules."
        ),
        hit_table,
        mo.md("## Comparative AFM surface metrics"),
        mo.md("Bow, warp, and roughness on the AFM field. These are comparative measurements."),
        mo.ui.table(view["surface"], page_size=6),
        chart(
            "gage_methods.png",
            "Mean brass block roughness (Sq) for the four height methods in the Gage study.",
        ),
        mo.md("## Recorded numbers"),
        mo.md(view["scored"]),
        mo.md("JMP: open `open_in_jmp.jsl` from the repo root. The laboratory procedure is `docs/SOP-MET-001.md`."),
    ]
    mo.vstack(rows)
    return


if __name__ == "__main__":
    app.run()
