#
# 2zc_curator_notes_to_grcm39.py - Step 2zc: the Curator's Notes of the mm10 database, carried to the GRCm39 database of the same version
#
# Written by Claude (Fable 5.2) for Rob Williams, 30 December 2026. Python's standard library only.
#
# Why. Step 3 writes the Curator's Notes of curator_notes.tsv into the mm10 file only. Step 6 carries them to GRCm39 when it makes the
# GRCm39 file from scratch; a version made by copying (5.19, step 2zb) needs them carried by themselves. The rule is step 6's: a note
# on a short variant gets the variant's GRCm39 place in its key (the row has the same id in both files), a note on a structural
# variant keeps its key (the callset's ID is on GRCm39 already), and mm10_key keeps the key as curator_notes.tsv wrote it.
#
# Reads and writes (not in git):  data/local/founder_db/UMHET3_founder_variants_v<VERSION>_mm10.sqlite (read), ..._mm39.sqlite (table curator_note)
# Run, after step 3 with WRITE_TABLES = True:   .venv/bin/python -I UMHET3/variant_browser/2zc_curator_notes_to_grcm39.py
#

import os, sqlite3

HERE = os.path.dirname(os.path.abspath(__file__))
FOLDER = os.path.join(HERE, "..", "..", "data", "local", "founder_db")
VERSION = "5.19"


def main():
    database = sqlite3.connect(os.path.join(FOLDER, "UMHET3_founder_variants_v%s_mm39.sqlite" % VERSION))
    database.execute("ATTACH DATABASE ? AS mm10", ("file:" + os.path.join(FOLDER, "UMHET3_founder_variants_v%s_mm10.sqlite" % VERSION) + "?mode=ro",))
    before = database.execute("SELECT COUNT(*) FROM curator_note").fetchone()[0]
    kept = added = not_moved = 0
    for note_id, key, page_id, author, date, note, source in database.execute("SELECT id, key, page_id, author, date, note, source FROM mm10.curator_note ORDER BY id").fetchall():
        new_key = key
        if key.startswith("variant "):
            found = database.execute("SELECT chromosome, position, ref, alt FROM variant WHERE id = ?", (int(page_id),)).fetchone()
            if not found: not_moved += 1; print("  not carried (its variant is not in the GRCm39 file): %s" % key); continue
            new_key = "variant %s:%d:%s>%s" % found
        row = (note_id, new_key, page_id, author, date, note, source, key)
        if database.execute("SELECT id, key, page_id, author, date, note, source, mm10_key FROM curator_note WHERE id = ?", (note_id,)).fetchone() == row: kept += 1; continue
        database.execute("INSERT OR REPLACE INTO curator_note (id, key, page_id, author, date, note, source, mm10_key) VALUES (?, ?, ?, ?, ?, ?, ?, ?)", row)
        added += 1; print("  carried: note %d, %s (mm10: %s)" % (note_id, new_key, key))
    database.commit()
    after, in_mm10 = database.execute("SELECT COUNT(*) FROM curator_note").fetchone()[0], database.execute("SELECT COUNT(*) FROM mm10.curator_note").fetchone()[0]
    print("Curator's Notes in the GRCm39 file of version %s: %d before, %d now (%d already there, %d carried, %d not carried); the mm10 file has %d" % (VERSION, before, after, kept, added, not_moved, in_mm10))
    assert after == in_mm10 - not_moved


if __name__ == "__main__":
    main()
