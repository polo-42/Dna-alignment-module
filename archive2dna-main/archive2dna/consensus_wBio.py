from Bio import SeqIO, motifs, AlignIO
from Bio.Align.Applications import MuscleCommandline
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from rapidfuzz import fuzz
import os, logging, sys

def main():
    if len(sys.argv) > 1:
        FILENAME_IN = sys.argv[1]
        if len(sys.argv) > 2:
            FILENAME_OUT = sys.argv[2]
        else :
            FILENAME_OUT = FILENAME_IN

        with open(FILENAME_IN,"r") as filer:
            dna = filer.read().split("\n")
        new_dna = correction(dna)
        with open(FILENAME_OUT,"w") as filew:
            filew.write("\n".join(new_dna))
 
def grouping(data):
    """groups dna segments bases on their similarity"""
    logging.info("start : clustering dna")
    clusters = []
    for seq in data :
        is_grouped = False
        for clr in clusters:
            if fuzz.ratio(seq,clr[0]) >= 85:
                clr.append(seq)
                is_grouped = True
                break
        if not is_grouped:
            clusters.append([seq])
    return clusters

def consensus(groups):
    """retrieve initial segments with a consensus based on an multiple alignment"""
    logging.info("start : retrieve data with consensus algorithm")
    DIR = "temp/"
    corrected_segments = []
    for gr in groups:
        sequences = []
        for n, line in enumerate(gr):
            sequences.append(SeqRecord(Seq(line),id=str(n)))
        SeqIO.write(sequences,DIR+"temp_sequences.faa","fasta")

        cline = MuscleCommandline(input=DIR+"temp_sequences.faa",out=DIR+"aligned_sequences.faa",quiet=True)
        os.system(str(cline))

        alignments = AlignIO.read(DIR+"aligned_sequences.faa","fasta")

        m = motifs.create([a.seq for a in alignments],alphabet="ATGC-")
        result = ""
        for s in m.consensus:
            if s != '-':
                result += s
        corrected_segments.append(result)
    return corrected_segments
  

def correction(data):
    clusters = grouping(data)
    new_dna = consensus([clr for clr in clusters if len(clr) >= 5])
    return new_dna

main()
