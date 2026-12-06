"""
Goal: Find amino acids which have been "glittered" in the mass-spec readout.
"""

from Bio import SeqIO

AA_WEIGHTS = {'G':57,'A':71,'S':87,'P':97,'V':99,'T':101,'C':103,
              'L':113,'I':113,'N':114,'D':115,'Q':128,'K':128,
              'E':129,'M':131,'H':137,'F':147,'R':156,'Y':163,'W':186,
              # adding extra AA for unknown letters in FASTA
              'X':0}

def map_peptide_location(mass_spec:list)->dict:
    """Format spectra text into dict."""
    pep_loc={}
    back_frag=[]
    front_frag=[]
    start=0
    end=0
    precursor=0
    for line in mass_spec:
        if 'peptide' in line:
            start,end = line.split(' ')[1].split('-')
            front_frag, back_frag = [], []   
        if 'precursor' in line:    
            precursor = int(line.split(' ')[1])
        if 'b ' in line:
            front_frag = [int(x) for x in line.split(' ')[1:]]
        if 'y ' in line:
            back_frag = [int(x) for x in line.split(' ')[1:]]
            pep_loc[(int(start)-1, int(end))]={
                'precursor':precursor,
                'front_frag':front_frag,
                'back_frag': back_frag}
    return pep_loc

def aa_frag_weight(aa:str, front_frag:bool=False)->int:
    weight = sum([AA_WEIGHTS[val] for val in aa])
    if front_frag is True:
        return weight + 1
    return weight + 19


protein_file=r'D:\CodingProjects\advent-bix\data\day_4\protein.fasta'
protein_fasta = next(SeqIO.parse(protein_file, 'fasta')).seq

mass_spec_readout = r'D:\CodingProjects\advent-bix\data\day_4\spectra.txt'
with open(mass_spec_readout, 'r') as fil:
    mass_spec = fil.readlines()

def calc_front_offset(back_weight:int, precursor_weight:int)->int:
    return precursor_weight-back_weight+1

def fetch_glitterd_aa(peptide_frag:str, reference_weights:list)->str:
    """Find all AAs with +25 offset."""
    letters = ''
    threshold=25
    # add unknown letter at end to allow complete length assessment
    # in loop below
    peptide_frag+='X'
    for idx in enumerate(peptide_frag[:-1], 1):
        front_frag = peptide_frag[:idx[0]]
        front_frag_weight = aa_frag_weight(front_frag, front_frag=True)
        if front_frag_weight+threshold == reference_weights[idx[0]-1]:
            letters+= front_frag[-1]
            threshold+=25
    return letters

glittered_letters=[]
pep_loc = map_peptide_location(mass_spec)
for (start, end) in pep_loc.keys():
    peptide_frag=protein_fasta[start:end]
    aa_weight=aa_frag_weight(peptide_frag)
    precursor=pep_loc[(start, end)]['precursor']
    n_glitter = (precursor - aa_weight) // 25 
    if n_glitter > 0: 
        reference_weights = sorted(
            pep_loc[(start, end)]['front_frag']+[
                calc_front_offset(x, precursor) 
                for x in pep_loc[(start, end)]['back_frag']])+[
        precursor-18] #total weight of the peptide_frag        
        print(peptide_frag, f'HAS {n_glitter} GLITTERS')
        glittered_letters.append(fetch_glitterd_aa(
                peptide_frag, reference_weights=reference_weights))
print(glittered_letters)
# KINDNESS IS MAGIC