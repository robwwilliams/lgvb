#
# 2u_fetch_sasani_bxd_calls.py - Step 2u of the founder variant database: fetch the joint variant calls of the sequenced BXD strains
#
# Written by Claude (Fable 5.2) for Rob Williams, 28 December 2026. Rob: "We just need to use the Sasani short read calls for 150 BXD
# strains at 37x coverage." And, 22 December 2026: "Download what you need!"
#
#   A download, not an analysis. The file is the merged GATK calls of Sasani et al. 2022 (Nature 605:497) at ENA, analysis ERZ2440686:
#   153 BXD samples and two libraries each of C57BL/6J and DBA/2J, on mm10, 33 GB. One connection to ENA gives about 0.65 MB a second
#   (14 hours); connections add up, so the file is fetched as PART_BYTES pieces over CONNECTIONS connections, each piece resumed if it
#   breaks, then joined and checked against the size and the MD5 that ENA publishes for it.
#   Added 28 December 2026, after the first run: the joined file had the right size and the wrong MD5. The file is BGZF, a chain of
#   small compressed blocks that each carry their own checksum, so every block is now checked, and each damaged stretch is fetched
#   again whole, in one request, and written in place. The first run had 50 damaged stretches among 2,335,313 blocks, each with about 200 wrong bytes, one for
#   about every connection that broke and was resumed. Only then is the MD5 taken.
#
# Writes (not in git):  data/local/sasani2022/Merged_gvcf_files_all_chromosomes_recalibrated_all_variants_PASSED.recode.vcf.gz
#                       (its index, bxd_vcf.tbi, is already there: 2,546,010 bytes, as ENA lists it)
# Run from the top of the repository:   nice -n 10 .venv/bin/python -I UMHET3/variant_browser/2u_fetch_sasani_bxd_calls.py
#
import concurrent.futures, hashlib, multiprocessing, os, struct, sys, time, urllib.request, zlib

URL = "http://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ244/ERZ2440686/Merged_gvcf_files_all_chromosomes_recalibrated_all_variants_PASSED.recode.vcf.gz"
SIZE = 33034995714                                                                     # bytes, from ENA's file report for ERZ2440686
MD5 = "ab3d6e35279ce53418078d8fcf6dc3d7"                                               # from the same report
FOLDER = "data/local/sasani2022"
DESTINATION = os.path.join(FOLDER, os.path.basename(URL))
PARTS = os.path.join(FOLDER, "parts")
PART_BYTES = 256 * 1024 * 1024
CONNECTIONS = 24
TRIES = 60                                                                             # for one piece, with PAUSE_SECONDS between them
PAUSE_SECONDS = 10
CHECKERS = 8                                                                           # processes that check the blocks
BGZF_MAGIC = b"\x1f\x8b\x08\x04"


def fetchPart(number):
    first, last = number * PART_BYTES, min(SIZE, (number + 1) * PART_BYTES) - 1
    path = os.path.join(PARTS, "part_%04d" % number)
    for attempt in range(TRIES):
        have = os.path.getsize(path) if os.path.exists(path) else 0
        if have == last - first + 1: return number
        if have > last - first + 1: os.remove(path); have = 0
        try:
            request = urllib.request.Request(URL, headers={"Range": "bytes=%d-%d" % (first + have, last), "User-Agent": "python-urllib"})
            with urllib.request.urlopen(request, timeout=60) as reply, open(path, "ab") as out:
                assert reply.status == 206, "the server did not honor the byte range"
                while True:
                    block = reply.read(1 << 20)
                    if not block: break
                    out.write(block)
        except Exception as error:
            print("piece %d, try %d: %s" % (number, attempt + 1, error), flush=True); time.sleep(PAUSE_SECONDS)
    raise SystemExit("piece %d could not be fetched" % number)


# ---- The blocks of the joined file: check each, and fetch the damaged ones again -----------------------------------------------------
def blockSizeAt(handle, offset):                                                       # the whole size of the BGZF block that starts here, or 0 if none does
    handle.seek(offset); head = handle.read(18)
    if len(head) < 18 or head[:4] != BGZF_MAGIC or head[12:14] != b"BC": return 0
    return struct.unpack_from("<H", head, 16)[0] + 1


def blockIsGood(block):
    try: data = zlib.decompress(block[18:-8], -15)
    except zlib.error: return False
    crc, length = struct.unpack_from("<II", block, len(block) - 8)
    return zlib.crc32(data) == crc and len(data) == length


def nextBlockStart(handle, position):                                                  # the first place at or after position where a block starts and another follows it
    while position < SIZE:
        handle.seek(position); chunk = handle.read(1 << 20)
        if not chunk: break
        at = chunk.find(BGZF_MAGIC)
        while at >= 0:
            size = blockSizeAt(handle, position + at)
            if size and (position + at + size >= SIZE or blockSizeAt(handle, position + at + size)): return position + at
            at = chunk.find(BGZF_MAGIC, at + 1)
        position += len(chunk) - 3
    return SIZE


def checkPiece(number):                                                                # the damaged stretches among the blocks that start in this piece: (start, end)
    first, last = number * PART_BYTES, min(SIZE, (number + 1) * PART_BYTES)
    damaged, good = [], 0
    with open(DESTINATION, "rb") as handle:
        offset = nextBlockStart(handle, first)
        while offset < last:
            size = blockSizeAt(handle, offset)
            if size:
                handle.seek(offset); block = handle.read(size)
                if len(block) == size and blockIsGood(block): offset += size; good += 1; continue
            end = nextBlockStart(handle, offset + 1)
            damaged.append((offset, end)); offset = end
    return good, damaged


def checkBlocks():
    with multiprocessing.Pool(CHECKERS) as pool: results = pool.map(checkPiece, range((SIZE + PART_BYTES - 1) // PART_BYTES), chunksize=1)
    return sum(good for good, _ in results), sorted(stretch for _, damaged in results for stretch in damaged)


def fetchWhole(start, end):                                                            # these bytes in one request, or nothing: no resuming
    for attempt in range(TRIES):
        try:
            request = urllib.request.Request(URL, headers={"Range": "bytes=%d-%d" % (start, end - 1), "User-Agent": "python-urllib"})
            with urllib.request.urlopen(request, timeout=60) as reply:
                assert reply.status == 206 and reply.headers.get("Content-Range", "").startswith("bytes %d-%d/" % (start, end - 1)), "the server did not honor the byte range"
                data = reply.read()
            if len(data) == end - start: return data
            print("bytes %d to %d, try %d: %d of %d bytes came" % (start, end, attempt + 1, len(data), end - start), flush=True)
        except Exception as error: print("bytes %d to %d, try %d: %s" % (start, end, attempt + 1, error), flush=True)
        time.sleep(PAUSE_SECONDS)
    raise SystemExit("bytes %d to %d could not be fetched" % (start, end))


def repair(damaged):
    for start, end in damaged:
        fresh = fetchWhole(start, end)
        at, whole = 0, True                                                            # the fresh bytes must be whole, good blocks
        while at < len(fresh) and whole:
            size = struct.unpack_from("<H", fresh, at + 16)[0] + 1 if fresh[at:at + 4] == BGZF_MAGIC else 0
            whole = bool(size) and at + size <= len(fresh) and blockIsGood(fresh[at:at + size]); at += size
        assert whole and at == len(fresh), "the bytes fetched again for %d to %d are not whole good blocks" % (start, end)
        with open(DESTINATION, "r+b") as handle:
            handle.seek(start); old = handle.read(end - start)
            differ = [i for i in range(len(old)) if old[i] != fresh[i]]
            handle.seek(start); handle.write(fresh)
        print("bytes %d to %d written again: %d of %d bytes differed, from +%d to +%d%s" % (start, end, len(differ), end - start, differ[0], differ[-1],
              "; the old bytes there were all zero" if not any(old[differ[0]:differ[-1] + 1]) else ""), flush=True)


def main():
    started = time.time()
    if os.path.exists(DESTINATION) and os.path.getsize(DESTINATION) == SIZE: print("already here:", DESTINATION)
    else:
        os.makedirs(PARTS, exist_ok=True)
        numbers = list(range((SIZE + PART_BYTES - 1) // PART_BYTES))
        with concurrent.futures.ThreadPoolExecutor(CONNECTIONS) as pool:
            for done, number in enumerate(pool.map(fetchPart, numbers), 1):
                if done % 10 == 0: print("%d of %d pieces in order, %.0f minutes" % (done, len(numbers), (time.time() - started) / 60), flush=True)
        with open(DESTINATION + ".joining", "wb") as out:
            for number in numbers:
                with open(os.path.join(PARTS, "part_%04d" % number), "rb") as part:
                    while True:
                        block = part.read(1 << 24)
                        if not block: break
                        out.write(block)
        assert os.path.getsize(DESTINATION + ".joining") == SIZE, "the joined file has the wrong size"
        os.replace(DESTINATION + ".joining", DESTINATION)
        for number in numbers: os.remove(os.path.join(PARTS, "part_%04d" % number))
        os.rmdir(PARTS)
    good, damaged = checkBlocks()
    print("%s good blocks, %d damaged stretches; %.0f minutes" % (format(good, ","), len(damaged), (time.time() - started) / 60), flush=True)
    if damaged:
        repair(damaged)
        good, damaged = checkBlocks()
        print("after the repair: %s good blocks, %d damaged stretches" % (format(good, ","), len(damaged)), flush=True)
        assert not damaged, "blocks are still damaged"
    digest = hashlib.md5()
    with open(DESTINATION, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 24), b""): digest.update(block)
    print("size %s bytes; MD5 %s: %s; %.0f minutes" % (format(os.path.getsize(DESTINATION), ","), digest.hexdigest(), "as ENA lists it" if digest.hexdigest() == MD5 else "NOT the MD5 ENA lists (%s)" % MD5, (time.time() - started) / 60))
    if digest.hexdigest() != MD5: sys.exit(1)


if __name__ == "__main__":
    main()
