import gzip
from optparse import OptionParser
import sys

# --------------------------------------------------
# Set up command-line options
# --------------------------------------------------
parser = OptionParser(usage="""Run annotation.py \n Usage: %prog [options]""")
parser.add_option("-c","--chrom",action = 'store',type = 'string',dest = 'CHROM',help = "")
(opt, args) = parser.parse_args()
if opt.CHROM == None:
    print('Basic usage')
    print('')
    print('     python vcf2convert.py -c Chr3A')
    print('')
    print('Common options')
    print('')
    print('     -c      chrom Name')
    sys.exit()

input_chrom = opt.CHROM


prefix = f'example/pooled.HaplotypeCaller.{input_chrom}.all'

fin  = gzip.open(f'{prefix}.vcf.gz', 'rt')
fout = gzip.open(f'{prefix}.convert.vcf.gz', 'wt', compresslevel=1)

for line in fin:
    fout.write(line)
    if line.startswith('#CHROM') == True:
        legend_LIST = line.rstrip('\n').split('\t')
        break

variantN = 0
passN = 0
convertN = 0
for line in fin:
    variantN += 1
    #if variantN > 1000000: break
    data_LIST = line.rstrip('\n').split('\t')

    totalN = 0
    alleleCount_DICT = {'.':0, '*':0}
    for idx in range(100):
        alleleCount_DICT[str(idx)] = 0

    for dataIDX in range(9, len(data_LIST)):
        data_LIST[dataIDX] = data_LIST[dataIDX].split(':')[0].replace('|', '/').split('/')
        allele1, allele2 = data_LIST[dataIDX]

        alleleCount_DICT[allele1] += 1
        alleleCount_DICT[allele2] += 1
        totalN += 2

    sorted_alleleCount = sorted(alleleCount_DICT.items(), key=lambda x: x[1], reverse=True)
    
    majorAllele = sorted_alleleCount[0][0]
    majorCount  = sorted_alleleCount[0][1]
    minorAllele = sorted_alleleCount[1][0]
    minorCount  = sorted_alleleCount[1][1]

    maf = minorCount / totalN

    if maf < 0.05: continue

    if majorAllele == '.' or minorAllele == '.':
        convertN += 1

    if len(data_LIST[4].split(',')) == 1:
        isBiallelic = 'T'
    else:
        isBiallelic = 'F'


    

    homoR = 0
    hetro = 0
    homoA = 0
    miss = 0
    for dataIDX in range(9, len(data_LIST)):
        allele1, allele2 = data_LIST[dataIDX]

        if allele1 == majorAllele:
            if allele2 == majorAllele:
                genotype = '0/0'
                homoR += 1
            elif allele2 == minorAllele:
                genotype = '0/1'
                hetro += 1
            else:
                genotype = './.'
                miss += 1
        elif allele1 == minorAllele:
            if allele2 == majorAllele:
                genotype = '0/1'
                hetro += 1
            elif allele2 == minorAllele:
                genotype = '1/1'
                homoA += 1
            else:
                genotype = './.'
                miss += 1
        else:
            genotype = './.'
            miss += 1
   
        data_LIST[dataIDX] = genotype

    missCall = miss / (homoR + hetro + homoA + miss)

    #REF
    data_LIST[3] = 'A'
    #ALT
    data_LIST[4] = 'T'
    #FILTER
    data_LIST[6] = f'G:{majorAllele}/{minorAllele}:{homoR}/{hetro}/{homoA}/{miss}:{maf:0.4f}:{missCall:0.4f}:{isBiallelic}'
    #FORMAT
    data_LIST[8] = 'GT'

    fout.write('\t'.join(data_LIST) + '\n')
    passN += 1
fout.close()

flog = open(f'{prefix}.convert.log', 'wt')
flog.write(f'{variantN}\t{passN}\t{convertN}\n')
flog.close()
