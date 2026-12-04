"""
Goal: Find all occurances of restriction enzyme's nick-sites based on forward 
and reverse compliment sequence of given FASTA file.
"""
import re

from Bio import SeqIO
from Bio.Seq import Seq

wreath_fasta = r'D:\CodingProjects\advent-bix\data\day_2\wreath.fasta'
keyword='XMASCANDY'
letter_map={
    'A':['A'],
    'C':['C'],
    'T':['T'],
    'G':['G'],
    'N':['A','T','G','C'],
    'X':['A','T','G','C'],
    'M':['A','C'],
    'D':['A','G','T'],
    'S':['C','G'],
    'Y':['C','T']
}
def restriction_enzyme_permutations(word: str) -> list[str]:
    """
    Recursively permute every letter referred in letter_map.
    """
    if not word:
        return [""]
    return [first + rest
            for first in letter_map[word[0]]
            for rest in restriction_enzyme_permutations(word[1:])]
restriction_sites = restriction_enzyme_permutations(keyword)
compliment_sites= [str(Seq(s).reverse_complement()) for s in restriction_sites]

sequence = "".join([
    str(rec.seq) for rec in SeqIO.parse(wreath_fasta, 'fasta')]) 
seq_len=len(sequence)
# extend sequence by just enough to catch a site if present
sequence+=str(next(SeqIO.parse(wreath_fasta, 'fasta')).seq)[
                :len(restriction_sites[0])-1]
# count positions for both forward and complimentary strand
positions=[]
for site in restriction_sites:
    positions.extend([m.start()+4 
                      for m in re.finditer(f'(?={site})', sequence)])
for site in compliment_sites:
    positions.extend([m.start()+4 
                      for m in re.finditer(f'(?={site})', sequence)])
print(positions)
# 4