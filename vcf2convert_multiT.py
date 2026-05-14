import gzip
from optparse import OptionParser
import sys
import os
import tempfile
import shutil
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED, as_completed


# --------------------------------------------------
# Worker function
# --------------------------------------------------
def convert_chunk(chunk_id, lines, temp_dir):
    """
    Convert one chunk of VCF variant lines and write temporary VCF file.
    Header lines are not written here.
    """

    tmp_path = os.path.join(temp_dir, f"chunk_{chunk_id:08d}.vcf")

    variantN = 0
    passN = 0
    convertN = 0

    with open(tmp_path, "wt") as fout:
        for line in lines:
            variantN += 1

            data_LIST = line.rstrip("\n").split("\t")

            totalN = 0

            alleleCount_DICT = defaultdict(int)

            # Keep original behavior: include possible zero-count alleles
            alleleCount_DICT["."] = 0
            alleleCount_DICT["*"] = 0
            for idx in range(100):
                alleleCount_DICT[str(idx)] = 0

            # Count alleles
            for dataIDX in range(9, len(data_LIST)):
                gt = data_LIST[dataIDX].split(":", 1)[0]
                gt = gt.replace("|", "/")
                alleles = gt.split("/")

                # Safer handling for malformed or haploid/missing genotype
                if len(alleles) != 2:
                    allele1, allele2 = ".", "."
                else:
                    allele1, allele2 = alleles

                data_LIST[dataIDX] = [allele1, allele2]

                alleleCount_DICT[allele1] += 1
                alleleCount_DICT[allele2] += 1
                totalN += 2

            sorted_alleleCount = sorted(
                alleleCount_DICT.items(),
                key=lambda x: x[1],
                reverse=True
            )

            majorAllele = sorted_alleleCount[0][0]
            majorCount = sorted_alleleCount[0][1]
            minorAllele = sorted_alleleCount[1][0]
            minorCount = sorted_alleleCount[1][1]

            if totalN == 0:
                continue

            maf = minorCount / totalN

            if maf < 0.05:
                continue

            if majorAllele == "." or minorAllele == ".":
                convertN += 1

            if len(data_LIST[4].split(",")) == 1:
                isBiallelic = "T"
            else:
                isBiallelic = "F"

            homoR = 0
            hetro = 0
            homoA = 0
            miss = 0

            for dataIDX in range(9, len(data_LIST)):
                allele1, allele2 = data_LIST[dataIDX]

                if allele1 == majorAllele:
                    if allele2 == majorAllele:
                        genotype = "0/0"
                        homoR += 1
                    elif allele2 == minorAllele:
                        genotype = "0/1"
                        hetro += 1
                    else:
                        genotype = "./."
                        miss += 1

                elif allele1 == minorAllele:
                    if allele2 == majorAllele:
                        genotype = "0/1"
                        hetro += 1
                    elif allele2 == minorAllele:
                        genotype = "1/1"
                        homoA += 1
                    else:
                        genotype = "./."
                        miss += 1

                else:
                    genotype = "./."
                    miss += 1

                data_LIST[dataIDX] = genotype

            denom = homoR + hetro + homoA + miss
            if denom == 0:
                continue

            missCall = miss / denom

            # REF
            data_LIST[3] = "A"

            # ALT
            data_LIST[4] = "T"

            # FILTER
            data_LIST[6] = (
                f"G:{majorAllele}/{minorAllele}:"
                f"{homoR}/{hetro}/{homoA}/{miss}:"
                f"{maf:0.4f}:{missCall:0.4f}:{isBiallelic}"
            )

            # FORMAT
            data_LIST[8] = "GT"

            fout.write("\t".join(data_LIST) + "\n")
            passN += 1

    return chunk_id, tmp_path, variantN, passN, convertN


# --------------------------------------------------
# Set up command-line options
# --------------------------------------------------
parser = OptionParser(usage="""Run vcf2convert_mt.py
Usage: %prog [options]""")

parser.add_option(
    "-c", "--chrom",
    action="store",
    type="string",
    dest="CHROM",
    help="chrom name"
)

parser.add_option(
    "-t", "--threads",
    action="store",
    type="int",
    dest="THREADS",
    default=4,
    help="number of worker threads [default: 4]"
)

parser.add_option(
    "-s", "--chunk-mb",
    action="store",
    type="int",
    dest="CHUNK_MB",
    default=10,
    help="chunk size in MB, based on uncompressed text size [default: 10]"
)

parser.add_option(
    "--keep-tmp",
    action="store_true",
    dest="KEEP_TMP",
    default=False,
    help="keep temporary chunk VCF files"
)

(opt, args) = parser.parse_args()

if opt.CHROM is None:
    print("Basic usage")
    print("")
    print("     python vcf2convert_mt.py -c Chr3A")
    print("")
    print("Common options")
    print("")
    print("     -c      chrom Name")
    print("     -t      number of threads")
    print("     -s      chunk size in MB")
    sys.exit()

input_chrom = opt.CHROM
num_threads = opt.THREADS
chunk_size = opt.CHUNK_MB * 1024 * 1024

prefix = f"temp/pooled.HaplotypeCaller.{input_chrom}.all"

input_vcf = f"{prefix}.vcf.gz"
output_vcf = f"{prefix}.convert.vcf.gz"
output_tmp_vcf = f"{output_vcf}.tmp"
output_log = f"{prefix}.convert.log"

tmp_parent = os.path.dirname(prefix)
if tmp_parent == "":
    tmp_parent = "."

temp_dir = tempfile.mkdtemp(
    prefix=os.path.basename(prefix) + ".chunks.",
    dir=tmp_parent
)

print(f"[INFO] input      : {input_vcf}")
print(f"[INFO] output     : {output_vcf}")
print(f"[INFO] threads    : {num_threads}")
print(f"[INFO] chunk size : {opt.CHUNK_MB} MB")
print(f"[INFO] temp dir   : {temp_dir}")


variantN_total = 0
passN_total = 0
convertN_total = 0

chunk_id = 0
results = {}
pending = set()

try:
    with gzip.open(input_vcf, "rt") as fin:
        # --------------------------------------------------
        # Read header
        # --------------------------------------------------
        header_lines = []

        for line in fin:
            header_lines.append(line)

            if line.startswith("#CHROM"):
                legend_LIST = line.rstrip("\n").split("\t")
                break
        else:
            raise RuntimeError("Cannot find #CHROM header line")

        # --------------------------------------------------
        # Read variant lines and submit chunks
        # --------------------------------------------------
        with ThreadPoolExecutor(max_workers=num_threads) as executor:
            chunk_lines = []
            chunk_bytes = 0

            for line in fin:
                chunk_lines.append(line)
                chunk_bytes += len(line.encode("utf-8"))

                if chunk_bytes >= chunk_size:
                    future = executor.submit(
                        convert_chunk,
                        chunk_id,
                        chunk_lines,
                        temp_dir
                    )
                    pending.add(future)

                    chunk_id += 1
                    chunk_lines = []
                    chunk_bytes = 0

                    # Prevent unlimited memory growth
                    if len(pending) >= num_threads * 4:
                        done, pending = wait(
                            pending,
                            return_when=FIRST_COMPLETED
                        )

                        for fut in done:
                            cid, tmp_path, vN, pN, cN = fut.result()
                            results[cid] = {
                                "tmp_path": tmp_path,
                                "variantN": vN,
                                "passN": pN,
                                "convertN": cN
                            }

            # Submit last chunk
            if len(chunk_lines) > 0:
                future = executor.submit(
                    convert_chunk,
                    chunk_id,
                    chunk_lines,
                    temp_dir
                )
                pending.add(future)
                chunk_id += 1

            # Collect remaining chunks
            for fut in as_completed(pending):
                cid, tmp_path, vN, pN, cN = fut.result()
                results[cid] = {
                    "tmp_path": tmp_path,
                    "variantN": vN,
                    "passN": pN,
                    "convertN": cN
                }

    total_chunks = chunk_id

    # --------------------------------------------------
    # Merge temporary VCF files in original order
    # --------------------------------------------------
    with gzip.open(output_tmp_vcf, "wt", compresslevel=1) as fout:
        for hline in header_lines:
            fout.write(hline)

        for cid in range(total_chunks):
            if cid not in results:
                raise RuntimeError(f"Missing chunk result: {cid}")

            tmp_path = results[cid]["tmp_path"]

            with open(tmp_path, "rt") as tin:
                for line in tin:
                    fout.write(line)

            variantN_total += results[cid]["variantN"]
            passN_total += results[cid]["passN"]
            convertN_total += results[cid]["convertN"]

    os.replace(output_tmp_vcf, output_vcf)

    # --------------------------------------------------
    # Write log
    # --------------------------------------------------
    with open(output_log, "wt") as flog:
        flog.write(f"{variantN_total}\t{passN_total}\t{convertN_total}\n")

    print("[INFO] done")
    print(f"[INFO] variants : {variantN_total}")
    print(f"[INFO] passed   : {passN_total}")
    print(f"[INFO] converted: {convertN_total}")

finally:
    if opt.KEEP_TMP:
        print(f"[INFO] temporary files kept: {temp_dir}")
    else:
        shutil.rmtree(temp_dir, ignore_errors=True)

    if os.path.exists(output_tmp_vcf):
        os.remove(output_tmp_vcf)