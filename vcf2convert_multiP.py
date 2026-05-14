import gzip
from optparse import OptionParser
import sys
import os
import tempfile
import shutil
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED, as_completed


def get_top2_alleles(allele_count):
    """
    Original code sorted all allele counts.
    This function finds top 2 alleles without sorting everything.
    """
    top1_allele = None
    top1_count = -1
    top2_allele = None
    top2_count = -1

    for allele, count in allele_count.items():
        if count > top1_count:
            top2_allele, top2_count = top1_allele, top1_count
            top1_allele, top1_count = allele, count
        elif count > top2_count:
            top2_allele, top2_count = allele, count

    return top1_allele, top1_count, top2_allele, top2_count


def convert_chunk_file(chunk_id, raw_path, converted_path):
    """
    Worker process:
    read one raw VCF chunk file, convert variants, write converted temp VCF.
    """

    variantN = 0
    passN = 0
    convertN = 0

    with open(raw_path, "rt") as fin, open(converted_path, "wt") as fout:
        for line in fin:
            variantN += 1
            data_LIST = line.rstrip("\n").split("\t")

            totalN = 0

            # Preserve original behavior:
            # '.', '*', and 0-99 alleles exist even when count is zero.
            alleleCount_DICT = {".": 0, "*": 0}
            for idx in range(100):
                alleleCount_DICT[str(idx)] = 0

            for dataIDX in range(9, len(data_LIST)):
                gt = data_LIST[dataIDX].split(":", 1)[0]
                gt = gt.replace("|", "/")
                alleles = gt.split("/")

                if len(alleles) != 2:
                    allele1, allele2 = ".", "."
                else:
                    allele1, allele2 = alleles

                data_LIST[dataIDX] = [allele1, allele2]

                if allele1 not in alleleCount_DICT:
                    alleleCount_DICT[allele1] = 0
                if allele2 not in alleleCount_DICT:
                    alleleCount_DICT[allele2] = 0

                alleleCount_DICT[allele1] += 1
                alleleCount_DICT[allele2] += 1
                totalN += 2

            if totalN == 0:
                continue

            majorAllele, majorCount, minorAllele, minorCount = get_top2_alleles(
                alleleCount_DICT
            )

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

    # raw chunk is no longer needed
    try:
        os.remove(raw_path)
    except OSError:
        pass

    return chunk_id, converted_path, variantN, passN, convertN


def submit_chunk(executor, chunk_id, raw_path, converted_path):
    return executor.submit(
        convert_chunk_file,
        chunk_id,
        raw_path,
        converted_path
    )


def main():
    parser = OptionParser(
        usage="""Run vcf2convert_mp.py
Usage: %prog [options]"""
    )

    parser.add_option(
        "-c", "--chrom",
        action="store",
        type="string",
        dest="CHROM",
        help="chrom name"
    )

    parser.add_option(
        "-p", "--processes",
        action="store",
        type="int",
        dest="PROCESSES",
        default=4,
        help="number of worker processes [default: 4]"
    )

    parser.add_option(
        "-s", "--chunk-mb",
        action="store",
        type="int",
        dest="CHUNK_MB",
        default=100,
        help="chunk size in MB, based on uncompressed VCF text [default: 100]"
    )

    parser.add_option(
        "--max-inflight",
        action="store",
        type="int",
        dest="MAX_INFLIGHT",
        default=None,
        help="maximum submitted chunks waiting/running [default: processes * 2]"
    )

    parser.add_option(
        "--keep-tmp",
        action="store_true",
        dest="KEEP_TMP",
        default=False,
        help="keep temporary chunk files"
    )

    opt, args = parser.parse_args()

    if opt.CHROM is None:
        print("Basic usage")
        print("")
        print("     python vcf2convert_mp.py -c Chr3A")
        print("")
        print("Common options")
        print("")
        print("     -c      chrom Name")
        print("     -p      number of processes")
        print("     -s      chunk size in MB")
        sys.exit()

    input_chrom = opt.CHROM
    num_processes = opt.PROCESSES
    chunk_size = opt.CHUNK_MB * 1024 * 1024

    if opt.MAX_INFLIGHT is None:
        max_inflight = num_processes * 2
    else:
        max_inflight = opt.MAX_INFLIGHT

    prefix = f"temp/pooled.HaplotypeCaller.{input_chrom}.all"

    input_vcf = f"{prefix}.vcf.gz"
    output_vcf = f"{prefix}.convert.vcf.gz"
    output_tmp_vcf = f"{output_vcf}.tmp"
    output_log = f"{prefix}.convert.log"

    tmp_parent = os.path.dirname(prefix)
    if tmp_parent == "":
        tmp_parent = "."

    temp_dir = tempfile.mkdtemp(
        prefix=os.path.basename(prefix) + ".mp_chunks.",
        dir=tmp_parent
    )

    print(f"[INFO] input       : {input_vcf}")
    print(f"[INFO] output      : {output_vcf}")
    print(f"[INFO] processes   : {num_processes}")
    print(f"[INFO] chunk size  : {opt.CHUNK_MB} MB")
    print(f"[INFO] max inflight: {max_inflight}")
    print(f"[INFO] temp dir    : {temp_dir}")

    variantN_total = 0
    passN_total = 0
    convertN_total = 0

    results = {}
    pending = set()
    chunk_id = 0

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

            with ProcessPoolExecutor(max_workers=num_processes) as executor:
                raw_fout = None
                raw_path = None
                chunk_bytes = 0

                def close_and_submit_current_chunk():
                    nonlocal raw_fout, raw_path, chunk_bytes, chunk_id, pending

                    if raw_fout is None:
                        return

                    raw_fout.close()

                    converted_path = os.path.join(
                        temp_dir,
                        f"chunk_{chunk_id:08d}.convert.vcf"
                    )

                    future = submit_chunk(
                        executor,
                        chunk_id,
                        raw_path,
                        converted_path
                    )

                    pending.add(future)

                    chunk_id += 1
                    raw_fout = None
                    raw_path = None
                    chunk_bytes = 0

                # --------------------------------------------------
                # Split input into raw chunk files
                # --------------------------------------------------
                for line in fin:
                    if raw_fout is None:
                        raw_path = os.path.join(
                            temp_dir,
                            f"chunk_{chunk_id:08d}.raw.vcf"
                        )
                        raw_fout = open(raw_path, "wt")

                    raw_fout.write(line)
                    chunk_bytes += len(line)

                    if chunk_bytes >= chunk_size:
                        close_and_submit_current_chunk()

                    # Avoid too many temporary files/jobs accumulating
                    if len(pending) >= max_inflight:
                        done, pending = wait(
                            pending,
                            return_when=FIRST_COMPLETED
                        )

                        for fut in done:
                            cid, cpath, vN, pN, cN = fut.result()
                            results[cid] = {
                                "converted_path": cpath,
                                "variantN": vN,
                                "passN": pN,
                                "convertN": cN
                            }

                # Submit final chunk
                close_and_submit_current_chunk()

                # Collect remaining chunks
                for fut in as_completed(pending):
                    cid, cpath, vN, pN, cN = fut.result()
                    results[cid] = {
                        "converted_path": cpath,
                        "variantN": vN,
                        "passN": pN,
                        "convertN": cN
                    }

        total_chunks = chunk_id

        # --------------------------------------------------
        # Merge converted temp files in original order
        # --------------------------------------------------
        with gzip.open(output_tmp_vcf, "wt", compresslevel=1) as fout:
            for hline in header_lines:
                fout.write(hline)

            for cid in range(total_chunks):
                if cid not in results:
                    raise RuntimeError(f"Missing chunk result: {cid}")

                converted_path = results[cid]["converted_path"]

                with open(converted_path, "rt") as tin:
                    for line in tin:
                        fout.write(line)

                variantN_total += results[cid]["variantN"]
                passN_total += results[cid]["passN"]
                convertN_total += results[cid]["convertN"]

        os.replace(output_tmp_vcf, output_vcf)

        with open(output_log, "wt") as flog:
            flog.write(
                f"{variantN_total}\t{passN_total}\t{convertN_total}\n"
            )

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


if __name__ == "__main__":
    main()