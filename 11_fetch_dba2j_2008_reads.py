#
# 11_fetch_dba2j_2008_reads.py - Fetch the reads of the DBA/2J mouse that Rob Williams and Xusheng Wang sequenced (Wang et al. 2016)
#
# Written by Claude (Fable 5.2) for Rob Williams, 29 December 2026. A download, not an analysis.
#
#   Why. Every DBA/2J call in the founder variant database starts from one Sanger sample, checked since version 5.17 against
#   the sequenced BXD strains. Rob Williams, 29 December 2026: "we can use the 100x coverage in Wang et al. 2016 to
#   independently validate and perhaps extend our DBA/2J sequence since that sample was definitely a JAX foundation stock
#   animal", and: "we still have 100X true DBA/2J sequence (much more than Sanger) from our own sample that we have oddly
#   ignored". These reads have not been used in this project. This step brings them to the drive Rob attached for them.
#
#   The reads. NCBI SRA009489 = study SRP001135, sample SAMN00003160: two F224 female littermates of the Jackson
#   Laboratory's DBA/2J foundation stock (F223), born 10 May 2008 (Wang et al. 2016, Nat Commun 7:10464, Methods).
#   46 runs at ENA: 16 Illumina (Genome Analyzer and Genome Analyzer II, paired; 161 Gb; 135 GB of FASTQ) and 30 SOLiD
#   mate-pair runs (240 Gb in color space; 313 GB of FASTQ).
#
#   The steps:
#     1. ENA's file report for the study: each run's FASTQ files with their sizes and MD5 checksums.
#     2. The files of the PLATFORMS wanted, smallest first, FILES_AT_ONCE at a time, are fetched in pieces of PART_BYTES over
#        CONNECTIONS connections in all. ENA gives one connection 0.2 to 0.6 MB a second, and connections add up to about
#        4 MB a second on this line. (The first start fetched one file at a time in 64 MB pieces: a small file then used
#        11 connections and came in at 1.7 MB a second. Stopped after 9 minutes and restarted as here.)
#        A piece is fetched whole in one request and kept only if the
#        server honored the range and sent every byte; a piece that breaks is fetched again from its start, never resumed.
#        (Step 2u resumed broken pieces, and each resumed piece came back with about 200 wrong bytes.)
#        A piece that holds ERROR_TEXT, the start of the server's own error message, is fetched again at once (see
#        "Wrong bytes" below).
#     3. The MD5 of the pieces in order is taken. If it is the one ENA lists, the pieces are joined into the file.
#     4. If it is not, the wrong piece is looked for and fetched again (see "Wrong bytes" below), and the MD5 is taken again.
#   Done files are skipped, so the step can be run again after an interruption, and again with SOLiD added to PLATFORMS.
#
#   Wrong bytes (30 December 2026). The run of 29 to 30 December fetched 597 GB to keep 125 GB: 20 of 61 files had a wrong
#   MD5 twice over, among them 15 of the 20 files above 7 GB, and each failure threw the whole file away. The counts fit
#   one wrong piece in about 400 (one in 6 GB), whatever the file: a file of 125 pieces then comes in right 7 times in 10,
#   one of 1,000 pieces 1 time in 12. Three tests placed the fault (their scripts and logs are in dba2j_2008_fetch_tests/):
#     - The drive keeps bytes: a file of known MD5 was written to it as 706 pieces by 48 threads, twice, and read back.
#       No piece differed.
#     - ENA describes one file: 150 requests for one byte of each of three files gave the same size, date, ETag and byte.
#     - The wrong bytes are the server's own. The 645 pieces of one file that were on the drive when the run was stopped
#       were fetched again and compared: 2 differed, each in one stretch of 201 bytes, and a third fetch showed one wrong
#       copy in the first fetch and one in the second (1 in 645 each time). The wrong stretch is text, in place of 201
#       bytes of the file:
#           <Error><Code>ConnectionClosedException</Code><Message>Premature end of Content-Length delimited message body
#           (expected: 17,699,264,740; received: 8,470,029)</Message><ErrorMessage/><RequestId/></Error>
#       ENA's server lost its own connection to its store, wrote the error into the stream, and went on; the reply kept
#       its length. HTTPS cannot catch this, since the bytes arrive exactly as the server sent them. Step 2u's "about 200
#       wrong bytes" in each resumed piece were very likely this message too.
#   So the first defense is in step 2: a piece that holds the text "<Error><Code>" is fetched again at once. Packed FASTQ
#   holds that run of 13 bytes by chance about once in 10^31 bytes. Steps 4a and 4b remain for damage of any other kind.
#   ENA lists one MD5 for a file and none for its parts, and a damaged gzip stream goes on unpacking without complaint
#   (the unpacker falls back into step within a few hundred bytes; the only checksum is at the end of the file). But the
#   text unpacked around the damage is scrambled, so it stops being FASTQ records. In trials on two of these files, damage
#   of 200 to 4,096 bytes at a known place was traced to the 256 KB block that holds it 120 times in 120; a single wrong
#   bit or byte, 55 times in 80 (fastq_locate_test.py; step11_repair_test.py runs steps 4a and 4b against a pretend server
#   that hands out damaged pieces). So step 4 is:
#     4a. The form check: the pieces are unpacked in order and the text is matched against the form of the file's own
#         first records (@run.number name, bases or colors, +, qualities; one read length if the first 2,000 share one).
#         The piece that holds the first broken record is fetched again, unpacking goes back to that piece's start, and so
#         on to the end of the file. A piece that comes back the same was right: the form is then loosened, once.
#         gzip's own checksum at the end of the file is checked on the way; if it alone fails, a wrong byte somewhere
#         left the form whole, and step 4b follows.
#     4b. If the MD5 is still wrong (damage that leaves the form whole): every piece is fetched a second time and the two
#         copies are compared; where they differ a third fetch decides. This costs the file's size once more.
#   A file that is still wrong keeps its pieces on the drive and is reported; the step does not fetch it again by itself.
#   The Illumina runs were started first: they are the half that today's tools read directly. The SOLiD runs are more
#   than twice the size and in color space (primer base T, then colors 0 to 3; mate pairs of 25 colors in 29 runs and of
#   50 in one). Rob Williams, 29 December 2026, asked whether to fetch them too: "Cue it since it will fit I hope on our
#   1 TB SSD. Wouldn't that have been a minor miracle in 2010." It fits: 448 GB in all, and the drive had 964 GB free.
#   So PLATFORMS now names both, and a second run, started when the first ends, fetches the SOLiD files.
#   The Illumina files come first in every run, so that a run that was interrupted finishes them before the SOLiD files.
#   (The first run was stopped on 29 December 2026 with 26 of the 32 Illumina files in, when the machine went onto a
#   phone's hotspot; a watcher starts this step again when it is back on the regular line, and stops it on the phone.)
#
# Writes (not in git):  <FOLDER>/<platform>/<run>_<n>.fastq.gz, and <FOLDER>/READ_ME.txt and files_checked.tsv
#                       <FOLDER>/pieces_fetched_again.tsv: one line per piece that was replaced, with what differed
# Writes (in git):      UMHET3/variant_browser/dba2j_2008_reads_fetch_run_info.txt
# Run from the top of the repository:   caffeinate -i nice -n 10 .venv/bin/python -I UMHET3/variant_browser/11_fetch_dba2j_2008_reads.py
#
import collections, concurrent.futures, datetime, hashlib, os, platform, re, sys, time, urllib.request, zlib

# ---- Settings ----------------------------------------------------------------------------------------------------------------------------
STUDY = "SRP001135"
REPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=%s&result=read_run&fields=run_accession,instrument_platform,instrument_model,library_layout,library_name,read_count,base_count,fastq_bytes,fastq_md5,fastq_ftp&format=tsv" % STUDY
FOLDER = "/Volumes/SANDISK SSD/DBA2J_2008_reads_SRA009489"                             # the 1 TB drive Rob attached on 29 December 2026 (ExFAT; eject before unplugging)
PLATFORMS = ["ILLUMINA", "ABI_SOLID"]                                                  # ILLUMINA (135 GB) and ABI_SOLID (313 GB, color space). ILLUMINA alone on 30 December 2026 for its last 3 files,
                                                                                       # the first run with the repair of step 4; then both again for the 20 SOLiD files still missing, 225 GB
                                                                                       # (Rob Williams, 30 December 2026: "Fetch now")
PART_BYTES = 16 * 1024 * 1024
CONNECTIONS = 48
FILES_AT_ONCE = 4
TRIES = 40                                                                             # for one piece, with PAUSE_SECONDS between them
PAUSE_SECONDS = 15
BLOCK_BYTES = 256 * 1024                                                               # the form check unpacks this many packed bytes at a time; PART_BYTES is a multiple of it
FETCHES_AGAIN = 3                                                                      # of one piece in the form check; a piece flagged once more ends the check for that file
FORM_OF_FIRST = 2000                                                                   # records at the start of a file that set its form
ERROR_TEXT = b"<Error><Code>"                                                          # how ENA's server starts the error message that it writes into a file's bytes
ERROR_TEXT_TRIES = 5                                                                   # a piece that holds the text this many times running is kept as it is, and the MD5 decides
ERROR_TEXTS_SEEN = []                                                                  # one entry per piece that arrived with the text: (file, piece)
RUN_RECORD = "UMHET3/variant_browser/dba2j_2008_reads_fetch_run_info.txt"


def filesWanted():
    """One entry per FASTQ file of the platforms wanted: run, platform, model, library, url, size, md5."""
    with urllib.request.urlopen(urllib.request.Request(REPORT, headers={"User-Agent": "python-urllib"}), timeout=120) as reply: lines = reply.read().decode("utf-8").strip().split("\n")
    names = lines[0].split("\t")
    wanted, runs = [], []
    for line in lines[1:]:
        row = dict(zip(names, line.split("\t")))
        runs.append(row)
        if row["instrument_platform"] not in PLATFORMS: continue
        for url, size, md5 in zip(row["fastq_ftp"].split(";"), row["fastq_bytes"].split(";"), row["fastq_md5"].split(";")):
            wanted.append({"run": row["run_accession"], "platform": row["instrument_platform"], "model": row["instrument_model"], "library": row["library_name"], "url": "https://" + url, "size": int(size), "md5": md5})
    return runs, sorted(wanted, key=lambda item: (PLATFORMS.index(item["platform"]), item["size"]))   # the platforms in the order of PLATFORMS, the smallest file of each first


def fetchPiece(job):
    """Bytes first to last of the file, whole, into path. Returns the bytes fetched over the wire (counting pieces fetched again)."""
    url, first, last, path = job[:4]
    if os.path.exists(path) and os.path.getsize(path) == last - first + 1:               # a piece left by an earlier run: kept unless it holds the server's error text
        with open(path, "rb") as piece:
            if ERROR_TEXT not in piece.read(): return 0
        ERROR_TEXTS_SEEN.append((os.path.basename(os.path.dirname(path)), os.path.basename(path)))
    spent, with_text = 0, 0
    for attempt in range(TRIES):
        try:
            request = urllib.request.Request(url, headers={"Range": "bytes=%d-%d" % (first, last), "User-Agent": "python-urllib"})
            with urllib.request.urlopen(request, timeout=90) as reply, open(path + ".part", "wb") as out:
                if reply.status != 206 or not reply.headers.get("Content-Range", "").startswith("bytes %d-%d/" % (first, last)): raise OSError("the server did not honor the byte range")
                tail, has_text = b"", False
                while True:
                    block = reply.read(1 << 20)
                    if not block: break
                    if ERROR_TEXT in tail + block: has_text = True                     # the text may lie across two blocks
                    tail = block[1 - len(ERROR_TEXT):]
                    out.write(block); spent += len(block)
            if os.path.getsize(path + ".part") == last - first + 1:
                if has_text:
                    with_text += 1; ERROR_TEXTS_SEEN.append((os.path.basename(os.path.dirname(path)), os.path.basename(path)))
                    if with_text < ERROR_TEXT_TRIES: continue                           # fetched again at once, without the pause
                os.replace(path + ".part", path); return spent
        except (OSError, ValueError): pass
        time.sleep(PAUSE_SECONDS)
    raise OSError("could not fetch bytes %d to %d of %s" % (first, last, url))


def md5OfFile(path):
    digest = hashlib.md5()
    with open(path, "rb") as source:
        while True:
            block = source.read(1 << 22)
            if not block: break
            digest.update(block)
    return digest.hexdigest()


def md5OfPieces(jobs):
    """The MD5 of the pieces read in order, which is the MD5 the joined file will have."""
    digest = hashlib.md5()
    for job in jobs:
        with open(job[3], "rb") as piece:
            while True:
                block = piece.read(1 << 22)
                if not block: break
                digest.update(block)
    return digest.hexdigest()


def formOfRecords(start_of_text, loose):
    """The form a record of this file must have, as a pattern that matches any number of whole records."""
    lines = start_of_text.split(b"\n")[:4 * FORM_OF_FIRST]
    lengths = {len(lines[n + 1]) for n in range(0, len(lines) - 4, 4)}
    name = re.escape(lines[0].split(b".")[0]) + rb"\.[0-9]+ [^\n]*"                    # @SRR029501.1 name
    if loose or len(lengths) != 1: return re.compile(rb"(?:@[^\n]+\n[A-Za-z0-9.]+\n\+[^\n]*\n[!-~]+\n)*")
    length = b"{%d}" % lengths.pop()
    return re.compile(rb"(?:" + name + rb"\n[A-Z0-9.]" + length + rb"\n\+[^\n]*\n[!-~]" + length + rb"\n)*")


def whatDiffers(old, new):
    """Words for how two copies of a piece differ, in blocks of 4 KiB."""
    if len(old) != len(new): return "the lengths differ"
    blocks = [n for n in range(0, len(old), 4096) if old[n:n + 4096] != new[n:n + 4096]]
    if not blocks: return "nothing"
    count = sum(1 for n in range(blocks[0], min(blocks[-1] + 4096, len(old))) if old[n] != new[n])
    first = next(n for n in range(blocks[0], len(old)) if old[n] != new[n]); last = next(n for n in range(min(blocks[-1] + 4095, len(old) - 1), -1, -1) if old[n] != new[n])
    return "%d bytes in %d blocks of 4 KiB, from byte %d to byte %d of the piece (%d bytes apart)" % (count, len(blocks), first, last, last - first + 1)


def fetchAgain(job, why, notes):
    """Fetches one piece afresh and says whether it changed. The old copy stays until the new one is whole."""
    path = job[3]
    if os.path.exists(path + ".again"): os.remove(path + ".again")                       # left by a run that was stopped
    with open(path, "rb") as piece: old = piece.read()
    spent = fetchPiece((job[0], job[1], job[2], path + ".again"))
    with open(path + ".again", "rb") as piece: new = piece.read()
    os.replace(path + ".again", path)
    notes.append((os.path.basename(os.path.dirname(path)), os.path.basename(path), why, whatDiffers(old, new)))
    return old != new, spent


def repairByForm(jobs, notes):
    """Step 4a. Unpacks the pieces in order and fetches again each piece that holds a broken record. Returns (words, bytes fetched)."""
    with open(jobs[0][3], "rb") as piece: start_of_text = zlib.decompressobj(wbits=31).decompress(piece.read(1 << 20))
    loose = False
    pattern = formOfRecords(start_of_text, loose)
    unpacker, rest, marks, times, spent, replaced, number = zlib.decompressobj(wbits=31), b"", {}, collections.Counter(), 0, 0, 0
    while number < len(jobs):
        marks[number] = (unpacker.copy(), rest); marks.pop(number - 2, None)             # the state at the start of this piece and of the one before
        broken, block_number, unpacking_failed = None, 0, False
        with open(jobs[number][3], "rb") as piece:
            while broken is None:
                block = piece.read(BLOCK_BYTES)
                if not block: break
                while block:
                    try: text = rest + unpacker.decompress(block)
                    except zlib.error: broken, unpacking_failed = block_number, True; break
                    rest = text[pattern.match(text).end():]
                    if rest.count(b"\n") >= 4: broken = block_number; break             # four whole lines that are not a record
                    if unpacker.eof: block = unpacker.unused_data; unpacker = zlib.decompressobj(wbits=31)   # a further gzip member
                    else: block = b""
                block_number += 1
        if broken is None and number == len(jobs) - 1 and rest: broken = block_number      # the file ends inside a record
        if broken is None: number += 1; continue
        again = [number - 1, number] if broken == 0 and number > 0 else [number]         # a record broken in a piece's first block may start in the piece before
        changed = False
        for one in again:
            times[one] += 1
            if times[one] > FETCHES_AGAIN: return "the form check gave up at piece %d, fetched %d times" % (one, FETCHES_AGAIN), spent
            differs, fetched = fetchAgain(jobs[one], "a broken record in block %d of piece %d" % (broken, number), notes)
            changed, spent, replaced = changed or differs, spent + fetched, replaced + (1 if differs else 0)
        if not changed:
            if unpacking_failed and number == len(jobs) - 1: return "every record has the form, but gzip's own checksum at the end of the file fails", spent
            if loose: return "the form check stopped at piece %d, which comes back the same" % number, spent
            loose, pattern = True, formOfRecords(start_of_text, True)                    # the piece was right: the form was too narrow for this file
        unpacker, rest, number = marks[again[0]][0].copy(), marks[again[0]][1], again[0]
    return "%d piece%s fetched again after the form check" % (replaced, "" if replaced == 1 else "s"), spent


def repairByCompare(jobs, pool, notes):
    """Step 4b. Fetches every piece a second time; where the copies differ a third fetch decides. Returns (words, bytes fetched)."""
    spent = sum(pool.map(fetchPiece, [(job[0], job[1], job[2], job[3] + ".second") for job in jobs]))
    replaced = 0
    for job in jobs:
        first_md5, second_md5 = md5OfFile(job[3]), md5OfFile(job[3] + ".second")
        if first_md5 != second_md5:
            if os.path.exists(job[3] + ".third"): os.remove(job[3] + ".third")
            spent += fetchPiece((job[0], job[1], job[2], job[3] + ".third"))
            third_md5 = md5OfFile(job[3] + ".third")
            with open(job[3], "rb") as piece: old = piece.read()
            with open(job[3] + ".second", "rb") as piece: new = piece.read()
            notes.append((os.path.basename(os.path.dirname(job[3])), os.path.basename(job[3]), "two fetches differ; the third agrees with %s" % ("the second" if third_md5 == second_md5 else "the first" if third_md5 == first_md5 else "neither"), whatDiffers(old, new)))
            if third_md5 == second_md5: os.replace(job[3] + ".second", job[3]); replaced += 1
            elif third_md5 != first_md5: os.replace(job[3] + ".third", job[3]); replaced += 1
            if os.path.exists(job[3] + ".third"): os.remove(job[3] + ".third")
        if os.path.exists(job[3] + ".second"): os.remove(job[3] + ".second")
    return "%d piece%s replaced after a second fetch of every piece" % (replaced, "" if replaced == 1 else "s"), spent


def fetchFile(item, pool, notes):
    """Fetches one file and checks its MD5. Returns (words, seconds, bytes over the wire)."""
    folder = os.path.join(FOLDER, item["platform"].lower()); os.makedirs(folder, exist_ok=True)
    destination = os.path.join(folder, os.path.basename(item["url"]))
    if os.path.exists(destination) and os.path.exists(destination + ".md5_ok") and os.path.getsize(destination) == item["size"]: return "already here, MD5 checked earlier", 0.0, 0
    started = time.time()
    parts = os.path.join(FOLDER, "pieces", os.path.basename(item["url"])); os.makedirs(parts, exist_ok=True)
    jobs = [(item["url"], first, min(first + PART_BYTES, item["size"]) - 1, os.path.join(parts, "piece_%05d" % number)) for number, first in enumerate(range(0, item["size"], PART_BYTES))]
    spent = sum(pool.map(fetchPiece, jobs))
    words = "MD5 as ENA lists it"
    if md5OfPieces(jobs) != item["md5"]:
        said, fetched = repairByForm(jobs, notes); spent += fetched; words += " (%s)" % said
        if md5OfPieces(jobs) != item["md5"]:
            said_too, fetched = repairByCompare(jobs, pool, notes); spent += fetched; words = "MD5 as ENA lists it (%s; then %s)" % (said, said_too)
            if md5OfPieces(jobs) != item["md5"]: return "MD5 WRONG after both repairs (%s; %s): the pieces are kept" % (said, said_too), time.time() - started, spent
    digest = hashlib.md5()
    with open(destination, "wb") as out:
        for job in jobs:
            with open(job[3], "rb") as piece:
                while True:
                    block = piece.read(1 << 22)
                    if not block: break
                    out.write(block); digest.update(block)
    if digest.hexdigest() != item["md5"] or os.path.getsize(destination) != item["size"]:
        os.remove(destination); return "MD5 WRONG as the file was joined, though right in pieces: the pieces are kept", time.time() - started, spent
    open(destination + ".md5_ok", "w").write(item["md5"] + "\n")
    for job in jobs: os.remove(job[3])
    os.rmdir(parts)
    return words, time.time() - started, spent


def main():
    started = time.time()
    assert os.path.isdir(os.path.dirname(FOLDER)), "the drive is not attached: " + os.path.dirname(FOLDER)
    os.makedirs(FOLDER, exist_ok=True)
    runs, wanted = filesWanted()
    lines = ["11_fetch_dba2j_2008_reads.py, started %s on %s (%s, Python %s)" % (datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.platform(), platform.python_version()),
             "A download: the reads of the DBA/2J mouse of Wang et al. 2016 (SRA009489 = %s), into %s" % (STUDY, FOLDER), "",
             "ENA lists %d runs: %s." % (len(runs), "; ".join("%s %d runs, %.1f Gb, %.1f GB of FASTQ" % (name, sum(1 for r in runs if r["instrument_platform"] == name), sum(int(r["base_count"]) for r in runs if r["instrument_platform"] == name) / 1e9,
                                                                                               sum(int(b) for r in runs if r["instrument_platform"] == name for b in r["fastq_bytes"].split(";")) / 1e9) for name in sorted({r["instrument_platform"] for r in runs}))),
             "Wanted now: %s; %d files, %.1f GB." % (", ".join(PLATFORMS), len(wanted), sum(item["size"] for item in wanted) / 1e9), ""]
    with open(os.path.join(FOLDER, "READ_ME.txt"), "w", encoding="utf-8") as out:
        out.write("DBA/2J reads of Wang et al. 2016 (Nat Commun 7:10464): NCBI SRA009489 = ENA study %s, sample SAMN00003160.\n"
                  "Two F224 female littermates of the Jackson Laboratory's DBA/2J foundation stock (F223), born 10 May 2008.\n"
                  "Fetched from ENA by UMHET3/variant_browser/11_fetch_dba2j_2008_reads.py of the bxd_mortality_rates_2026 repository, from %s on.\n"
                  "Each .fastq.gz here has the MD5 that ENA lists for it (the .md5_ok file beside it holds that MD5); files_checked.tsv lists them.\n"
                  "illumina/: paired Genome Analyzer and Genome Analyzer II runs. abi_solid/, if present: SOLiD mate-pair runs, in color space.\n" % (STUDY, datetime.datetime.now().strftime("%d %B %Y").lstrip("0")))
    results, notes = [], []
    with concurrent.futures.ThreadPoolExecutor(CONNECTIONS) as pool, concurrent.futures.ThreadPoolExecutor(FILES_AT_ONCE) as files:
        for number, (item, (words, seconds, spent)) in enumerate(zip(wanted, files.map(lambda one: fetchFile(one, pool, notes), wanted)), 1):
            results.append((item, words, seconds, spent))
            print("%3d of %d  %-28s %7.2f GB  %s%s   %.1f hours in, %.1f GB so far; pieces with the server's error text so far: %d" % (number, len(wanted), os.path.basename(item["url"]), item["size"] / 1e9, words, "  (%.0f s)" % seconds if seconds > 1 else "",
                  (time.time() - started) / 3600, sum(s for _i, _w, _t, s in results) / 1e9, len(ERROR_TEXTS_SEEN)), flush=True)
            with open(os.path.join(FOLDER, "files_checked.tsv"), "w", encoding="utf-8") as out:
                out.write("file\trun\tplatform\tinstrument\tlibrary\tbytes\tmd5_listed_by_ena\tresult\n")
                for done, done_words, _seconds, _spent in results: out.write("%s\t%s\t%s\t%s\t%s\t%d\t%s\t%s\n" % (os.path.basename(done["url"]), done["run"], done["platform"], done["model"], done["library"], done["size"], done["md5"], done_words))
            with open(os.path.join(FOLDER, "pieces_fetched_again.tsv"), "w", encoding="utf-8") as out:
                out.write("file\tpiece\twhy\twhat_differed\n")
                for note in list(notes): out.write("\t".join(note) + "\n")
    good = sum(1 for _item, words, _s, _b in results if not words.startswith("MD5 WRONG"))
    lines += ["%-28s %-12s %-28s %10s  %s" % ("file", "run", "instrument", "GB", "result")]
    lines += ["%-28s %-12s %-28s %10.2f  %s" % (os.path.basename(item["url"]), item["run"], item["model"], item["size"] / 1e9, words) for item, words, _s, _b in sorted(results, key=lambda r: os.path.basename(r[0]["url"]))]
    pieces_in_all = sum(-(-item["size"] // PART_BYTES) for item, words, _s, spent in results if spent > 0)
    by_file = collections.Counter(name for name, _piece in ERROR_TEXTS_SEEN)
    lines += ["", "Pieces that arrived with the server's error text in them and were fetched again at once: %d, in files of %d pieces in all%s" % (len(ERROR_TEXTS_SEEN), pieces_in_all, "".join("\n   %-28s %d" % pair for pair in sorted(by_file.items())))]
    lines += ["", "Pieces fetched again in step 4 (%d): file, piece, why, what differed between the old copy and the new" % len(notes)] + ["   " + "  |  ".join(note) for note in notes]
    lines += ["", "%d of %d files are here with the MD5 that ENA lists; %.1f GB fetched in this run, in %.1f hours." % (good, len(results), sum(spent for _i, _w, _s, spent in results) / 1e9, (time.time() - started) / 3600)]
    with open(RUN_RECORD, "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    print("\n".join(lines[-2:]))
    if good < len(results): sys.exit(1)


if __name__ == "__main__":
    main()
