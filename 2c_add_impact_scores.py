#
# 2c_add_impact_scores.py - Step 2c of the UM-HET3 & BXD variant browser: two impact scores, SIFT and phyloP
#
# Written by Claude (Opus 5.5) for Rob Williams, 7 December 2026. Rob asked for "some new-wave impact score for variants"; offered
# SIFT and phyloP as a first layer, he answered: "Yes, add those two".
#   - SIFT (missense variants only). How well an amino-acid change is tolerated, judged from how the residue varies among related
#     proteins: 0 to 1, and 0.05 or less is called deleterious. Scores come from Ensembl release 102 (the release of our gene models),
#     taken from its VEP cache for mouse, GRCm38: the score of the variant's change in the transcript the page shows. Ensembl marks
#     predictions built from too few related sequences as "low confidence". (SIFT: Vaser et al. 2016, Nat Protoc 11:1.)
#     The cache is written in Perl's Storable format; the Perl that comes with macOS and Linux reads it, through the short Perl
#     program in this script.
#   - phyloP (every base). Conservation among 60 vertebrates (UCSC, mm10): positive where a base changed more slowly than neutral
#     DNA over evolution, negative where faster. (phyloP: Pollard et al. 2010, Genome Res 20:110.) A SNP takes the value at its base;
#     an indel the mean over the reference bases it changes; a structural variant the highest value within its span (an insertion:
#     the two bases beside it), with its mean kept too. Read by this script's own reader of the bigWig format.
#   - Checks: Ensembl's protein must carry our reference amino acid at our residue (a change where it does not, 1% of them, gets no
#     score); and scores of 0.05 or less must be exactly the ones Ensembl calls deleterious.
#
# Inputs (not in git):  data/local/ensembl_102/vep/mus_musculus_vep_102_GRCm38.tar.gz (unpacked here into data/local/ensembl_102/vep/);
#                       data/local/ucsc_phylop/mm10.60way.phyloP60way.bw; the database of steps 2 and 2b
# Writes:               columns phylop, sift_score and sift of the table variant; phylop_max and phylop_mean of structural_variant
#                       (database version 5); impact_scores_run_info.txt (in git)
# Run from the top of the repository:   .venv/bin/python -I 2c_add_impact_scores.py        (needs numpy)
#

import collections, datetime, os, platform, sqlite3, struct, subprocess, tarfile, time, zlib
import numpy

DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.2_mm10.sqlite"
VEP_CACHE = "data/local/ensembl_102/vep/mus_musculus_vep_102_GRCm38.tar.gz"
VEP_FOLDER = "data/local/ensembl_102/vep/cache"
PHYLOP = "data/local/ucsc_phylop/mm10.60way.phyloP60way.bw"
RUN_RECORD = "impact_scores_run_info.txt"
DATABASE_VERSION = 5
CHROMOSOMES = [str(number) for number in range(1, 20)] + ["X"]
AMINO_ACID = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
              "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}
counts = collections.Counter()

# Ensembl's matrix of predictions (Bio::EnsEMBL::Variation::ProteinFunctionPredictionMatrix): after unzipping, "VEP", then for each
# residue 20 two-byte values, one per amino acid in the order ACDEFGHIKLMNPQRSTVWY; a value's top 2 bits are the prediction (0 tolerated,
# 1 deleterious, 2 and 3 the same with low confidence) and its low 10 bits the score times 1,000; 0xFFFF is no prediction. The place of
# the prediction bits was read from the data: codes 1 and 3 come only with scores of 0.05 or less, codes 0 and 2 with 0.05 or more.
PERL_SIFT_READER = r'''
use strict; use warnings; use Storable qw(fd_retrieve); use Compress::Zlib;
my ($wanted_file, $folder) = @ARGV;
my %wanted;
open(my $in, "<", $wanted_file) or die; while (<$in>) { chomp; my ($t, $pos, $alt) = split /\t/; push @{$wanted{$t}}, [$pos, $alt]; } close $in;
my @aas = split //, "ACDEFGHIKLMNPQRSTVWY"; my %aa_index = map { $aas[$_] => $_ } 0 .. $#aas;
my %prediction = (0 => "tolerated", 1 => "deleterious", 2 => "tolerated - low confidence", 3 => "deleterious - low confidence");
my %done;
opendir(my $top, $folder) or die;
for my $chromosome (sort grep { !/^\./ && -d "$folder/$_" } readdir $top) {
  opendir(my $dir, "$folder/$chromosome") or die;
  for my $file (sort grep { /^\d+-\d+\.gz$/ } readdir $dir) {
    open(my $fh, "-|", "gzip", "-dc", "$folder/$chromosome/$file") or die;
    my $cache = fd_retrieve($fh); close $fh;
    for my $tr (@{$cache->{$chromosome} || []}) {
      my $id = $tr->{stable_id}; next unless $id && $wanted{$id} && !$done{$id};
      my $vef = $tr->{_variation_effect_feature_cache} || {};
      my $sift = ($vef->{protein_function_predictions} || {})->{sift};
      my $peptide = $vef->{peptide} || "";
      if (!$sift || !$sift->{matrix}) { print join("\t", $id, "none"), "\n"; $done{$id} = 1; next; }
      my $matrix = $sift->{matrix_compressed} ? Compress::Zlib::memGunzip($sift->{matrix}) : $sift->{matrix};
      die "not a VEP matrix in $id" unless substr($matrix, 0, 3) eq "VEP";
      for my $item (@{$wanted{$id}}) {
        my ($pos, $alt) = @$item;
        my $ref = substr($peptide, $pos - 1, 1);
        my @out = ($id, $pos, $ref, $alt);
        for my $aa ($ref, $alt) {
          my $offset = 3 + ($pos - 1) * 40 + ($aa_index{$aa} // 0) * 2;
          my $raw = $offset + 2 <= length($matrix) && exists $aa_index{$aa} ? unpack("v", substr($matrix, $offset, 2)) : 0xFFFF;
          if ($raw == 0xFFFF) { push @out, "", ""; } else { push @out, sprintf("%.3f", ($raw & 0x3FF) / 1000), $prediction{$raw >> 14} // "code " . ($raw >> 14); }
        }
        print join("\t", @out), "\n";
      }
      $done{$id} = 1;
    }
  }
}
'''


# ---- Step 1. SIFT, from Ensembl 102's VEP cache ------------------------------------------------------------------------------------------------
def unpackCache():                                                                     # the transcript files only (not the known variants), once
    marker = os.path.join(VEP_FOLDER, "unpacked.txt")
    if os.path.exists(marker): return
    os.makedirs(VEP_FOLDER, exist_ok=True)
    with tarfile.open(VEP_CACHE, "r:gz") as archive:
        for member in archive:
            parts = member.name.split("/")                                             # mus_musculus/102_GRCm38/<chromosome>/<start>-<end>.gz
            if not member.isfile() or len(parts) != 4 or parts[2] not in CHROMOSOMES or not parts[3].endswith(".gz") or "_var" in parts[3]: continue
            if not parts[3].split(".")[0].replace("-", "").isdigit(): continue
            os.makedirs(os.path.join(VEP_FOLDER, parts[2]), exist_ok=True)
            with archive.extractfile(member) as source, open(os.path.join(VEP_FOLDER, parts[2], parts[3]), "wb") as target: target.write(source.read())
            counts["VEP cache: transcript files unpacked"] += 1
    with open(marker, "w") as handle: handle.write(datetime.datetime.now().isoformat() + "\n")


def siftScores(database):                                                              # variant id: (score, prediction)
    wanted, by_key, our_reference = set(), collections.defaultdict(list), {}
    for variant, transcript, residue, detail in database.execute("SELECT id, transcript, residue, detail FROM variant WHERE function = 'Nonsynonymous'"):
        ref, alt = [part.strip() for part in detail.split(",")[0].split("→")]          # "I → V, Ata → Gta, 247"
        key = (transcript, int(residue), alt)
        wanted.add(key); by_key[key].append(variant); our_reference[key] = ref
    wanted_file = os.path.join(VEP_FOLDER, "wanted.tsv")
    with open(wanted_file, "w") as handle:
        for transcript, residue, alt in sorted(wanted): handle.write("%s\t%d\t%s\n" % (transcript, residue, alt))
    reply = subprocess.run(["perl", "-e", PERL_SIFT_READER, wanted_file, VEP_FOLDER], capture_output=True, text=True, check=True).stdout
    scores, compared, same = {}, 0, 0
    for line in reply.splitlines():
        fields = line.split("\t")
        if fields[1] == "none": counts["SIFT: transcripts without a matrix"] += 1; continue
        transcript, residue, ref_aa, alt, _, _, score, prediction = fields              # the reference amino acid itself has no prediction in Ensembl's matrices
        key = (transcript, int(residue), alt)
        compared += 1
        if ref_aa != our_reference[key]: counts["SIFT: left out: Ensembl's protein has another amino acid at that residue"] += 1; continue
        same += 1
        if not score: counts["SIFT: changes without a prediction"] += 1; continue
        for variant in by_key[key]: scores[variant] = (float(score), prediction)
    deleterious_called = [s for s, p in scores.values() if p.startswith("deleterious")]
    assert all(p in ("tolerated", "deleterious", "tolerated - low confidence", "deleterious - low confidence") for s, p in scores.values()), "an unknown SIFT prediction code"
    assert all(s <= 0.05 for s in deleterious_called) and all(s >= 0.05 for s, p in scores.values() if p.startswith("tolerated")), "SIFT predictions and scores disagree"   # 0.050 is rounded
    assert same / max(1, compared) > 0.95, "Ensembl's proteins disagree with ours at too many residues: %d of %d agree" % (same, compared)
    counts["SIFT: missense changes asked for"] = len(wanted)
    counts["SIFT: variants scored"] = len(scores)
    counts["SIFT: deleterious (0.05 or less)"] = len(deleterious_called)
    counts["SIFT: low confidence"] = sum(1 for s, p in scores.values() if "low" in p)
    counts["check: changes where Ensembl's protein has our reference amino acid"] = same
    counts["check: changes compared"] = compared
    return scores


# ---- Step 2. phyloP, from UCSC's bigWig file -------------------------------------------------------------------------------------------------
class BigWig:                                                                          # a reader of the bigWig format (Kent et al. 2010), enough for whole chromosomes
    def __init__(self, path):
        self.handle = open(path, "rb")
        header = self.read(0, 64)
        magic, _, _, chromosome_tree, _, index_offset = struct.unpack("<IHHQQQ", header[:32])
        assert magic == 0x888FFC26, "not a bigWig file"
        self.chromosomes = self.readChromosomeTree(chromosome_tree)                    # name: (id, size)
        self.blocks = collections.defaultdict(list)                                    # id: [(offset, size)]
        self.readIndex(index_offset)

    def read(self, offset, size):
        self.handle.seek(offset); return self.handle.read(size)

    def readChromosomeTree(self, offset):
        magic, _, key_size, _, _ = struct.unpack("<IIIIQ", self.read(offset, 24))
        assert magic == 0x78CA8C91
        found = {}
        def node(at):
            is_leaf, _, count = struct.unpack("<BBH", self.read(at, 4))
            items = self.read(at + 4, count * (key_size + 8))
            for i in range(count):
                item = items[i * (key_size + 8):(i + 1) * (key_size + 8)]
                key = item[:key_size].rstrip(b"\0").decode()
                if is_leaf: found[key] = struct.unpack("<II", item[key_size:])
                else: node(struct.unpack("<Q", item[key_size:])[0])
        node(offset + 32)
        return found

    def readIndex(self, offset):
        assert struct.unpack("<I", self.read(offset, 4))[0] == 0x2468ACE0
        def node(at):
            is_leaf, _, count = struct.unpack("<BBH", self.read(at, 4))
            size = 32 if is_leaf else 24
            items = self.read(at + 4, count * size)
            for i in range(count):
                fields = struct.unpack("<IIIIQQ" if is_leaf else "<IIIIQ", items[i * size:(i + 1) * size])
                if is_leaf: self.blocks[fields[0]].append((fields[4], fields[5]))
                else: node(fields[4])
        node(offset + 48)

    def chromosome(self, name):                                                         # every base of one chromosome: float32, NaN where there is no value
        chromosome_id, length = self.chromosomes[name]
        values = numpy.full(length, numpy.nan, dtype=numpy.float32)
        for offset, size in sorted(self.blocks[chromosome_id]):
            data = zlib.decompress(self.read(offset, size))
            _, start, _, step, span, kind, _, count = struct.unpack("<IIIIIBBH", data[:24])
            body = data[24:]
            if kind == 3:                                                              # fixedStep
                items = numpy.frombuffer(body, dtype="<f4", count=count)
                if step == 1 and span == 1: values[start:start + count] = items
                else:
                    for i in range(count): values[start + i * step:start + i * step + span] = items[i]
            elif kind == 2:                                                            # variableStep
                items = numpy.frombuffer(body, dtype=[("start", "<u4"), ("value", "<f4")], count=count)
                for s, v in items: values[s:s + span] = v
            else:                                                                      # bedGraph
                items = numpy.frombuffer(body, dtype=[("start", "<u4"), ("end", "<u4"), ("value", "<f4")], count=count)
                for s, e, v in items: values[s:e] = v
        return values


def phylopScores(database):
    wig = BigWig(PHYLOP)
    variant_rows, sv_rows = [], []
    for chromosome in CHROMOSOMES:
        values = wig.chromosome("chr" + chromosome)
        ids, positions, ref_lengths, alt_lengths = [], [], [], []
        for variant, position, ref, alt in database.execute("SELECT id, position, ref, alt FROM variant WHERE chromosome = ?", (chromosome,)):
            ids.append(variant); positions.append(position); ref_lengths.append(len(ref)); alt_lengths.append(max(len(a) for a in alt.split(",")))
        positions = numpy.array(positions, dtype=numpy.int64); ref_lengths = numpy.array(ref_lengths); alt_lengths = numpy.array(alt_lengths)
        result = values[positions - 1].astype(numpy.float64)                            # a SNP: its base
        for i in numpy.nonzero((ref_lengths > 1) | (alt_lengths > 1))[0]:              # an indel: the reference bases it changes, or the two beside an insertion
            first, last = (positions[i] + 1, positions[i] + ref_lengths[i] - 1) if ref_lengths[i] > 1 else (positions[i], positions[i] + 1)
            span = values[first - 1:last]
            result[i] = numpy.nan if numpy.all(numpy.isnan(span)) else float(numpy.nanmean(span))
        variant_rows += [(None if numpy.isnan(value) else round(float(value), 3), variant) for variant, value in zip(ids, result)]
        for sv, kind, start, end in database.execute("SELECT id, kind, start, end FROM structural_variant WHERE chromosome = ?", (chromosome,)):
            span = values[start - 2:start] if kind == "INS" else values[start - 1:end]
            if numpy.all(numpy.isnan(span)): sv_rows.append((None, None, sv)); continue
            sv_rows.append((round(float(numpy.nanmax(span)), 3), round(float(numpy.nanmean(span)), 3), sv))
        counts["phyloP: chromosomes read"] += 1
        print("  phyloP, chromosome %s: %d variants" % (chromosome, len(ids)), flush=True)
    counts["phyloP: variants with a value"] = sum(1 for value, _ in variant_rows if value is not None)
    counts["phyloP: variants without (no alignment there)"] = sum(1 for value, _ in variant_rows if value is None)
    counts["phyloP: SNPs and indels of 2 or more (conserved)"] = sum(1 for value, _ in variant_rows if value is not None and value >= 2)
    counts["phyloP: structural variants with a value"] = sum(1 for row in sv_rows if row[0] is not None)
    return variant_rows, sv_rows


# ---- Step 3. The database --------------------------------------------------------------------------------------------------------------------
def addColumns(database, table, columns):
    present = {row[1] for row in database.execute("PRAGMA table_info(%s)" % table)}
    for name, kind in columns:
        if name not in present: database.execute("ALTER TABLE %s ADD COLUMN %s %s" % (table, name, kind))


def build():
    started = time.time()
    database = sqlite3.connect(DATABASE)
    if os.path.exists(VEP_CACHE):                                                      # SIFT needs the VEP cache; phyloP alone can be added without it
        unpackCache()
        sift = siftScores(database)
        print("SIFT: %d variants scored" % len(sift), flush=True)
    else:
        sift = None; counts["SIFT: not added this time (the VEP cache is not here yet)"] = 1
    variant_phylop, sv_phylop = phylopScores(database)
    addColumns(database, "variant", [("phylop", "REAL"), ("sift_score", "REAL"), ("sift", "TEXT")])
    addColumns(database, "structural_variant", [("phylop_max", "REAL"), ("phylop_mean", "REAL")])
    database.executemany("UPDATE variant SET phylop = ? WHERE id = ?", variant_phylop)
    if sift is not None:
        database.execute("UPDATE variant SET sift_score = NULL, sift = NULL")
        database.executemany("UPDATE variant SET sift_score = ?, sift = ? WHERE id = ?", [(score, "%.2f %s" % (score, prediction), variant) for variant, (score, prediction) in sift.items()])
    database.executemany("UPDATE structural_variant SET phylop_max = ?, phylop_mean = ? WHERE id = ?", sv_phylop)
    facts = [("SIFT from", "Ensembl release 102, VEP cache mus_musculus_vep_102_GRCm38 (SIFT: Vaser et al. 2016, Nat Protoc 11:1)"),
             ("phyloP from", "UCSC mm10.60way.phyloP60way.bw, 60 vertebrates (phyloP: Pollard et al. 2010, Genome Res 20:110)"),
             ("database version", str(DATABASE_VERSION)), ("impact scores added", datetime.datetime.now().strftime("%Y-%m-%d %H:%M"))]
    database.executemany("DELETE FROM source WHERE item = ?", [(item,) for item, _ in facts])
    database.executemany("INSERT INTO source VALUES (?, ?)", facts)
    database.commit()
    with open(RUN_RECORD, "w", encoding="utf-8") as handle:
        handle.write("Run record of 2c_add_impact_scores.py\n")
        for item, value in facts: handle.write("%s: %s\n" % (item, value))
        handle.write("built by: 2c_add_impact_scores.py\npython: %s (numpy %s) on %s\nminutes: %.1f\n\n" % (platform.python_version(), numpy.__version__, platform.platform(), (time.time() - started) / 60))
        for key in sorted(counts): handle.write("%-75s %d\n" % (key, counts[key]))
    print(open(RUN_RECORD, encoding="utf-8").read())


if __name__ == "__main__": build()
