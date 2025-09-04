import argparse
from Bio import SeqIO
from collections import Counter
import matplotlib.pyplot as plt
import csv as csv

def main():
    #creates a argument parser object that handles the user's command line input
    parser = argparse.ArgumentParser(description="DNA/Protein Sequence Analyzer")

    #adds an argument to the object that requires a FASTA file (--file), that is a string and is required, if not then the program will crash
    parser.add_argument('--file', type=str, required=True, help='Path to FASTA file')

    #adding more command line options such as GC-content, reverse complement, DNA -> protein translation and showing codon frequency tables
    parser.add_argument('--gc', action='store_true', help='Calculate GC content')
    parser.add_argument('--reverse', action='store_true', help='Get reverse complement')
    parser.add_argument('--translate', action='store_true', help='Translate DNA to protein')
    parser.add_argument('--codon-usage', action='store_true', help='Calculate codon usage')
    #action = 'store_true' tells the code to set args.gc to TRUE if it is present

    #adds argument for user to save results of their DNA sequence analyser to an output file
    parser.add_argument('--output', type=str, help='Save results to file')
    results = [] #done to store results requested by user e.g. GC content

    #alpha sorts the codon usage by alphabetical order, count sorts the codon usage by number of codons
    parser.add_argument('--sort', choices=['alpha', 'count'], default='alpha', help='Sort codon usage by alpha or count')

    #command line option to plot a bar chart for codon usage if the user passes in a file name e.g. codon.png
    parser.add_argument('--plot', type=str, help='Save codon usage plot to file (PNG)')
    
    #command line option to save results such as codon usage to a CSV file
    parser.add_argument('--csv', type=str, help='Write results to CSV file')
    
    #args is a variable, an object that collects and stores whatever is typed in by the user (in this case the FASTA file)
    args = parser.parse_args()

    #this is a formatted print statement that prints out the file the user inputted
    print(f"🔬 Input file: {args.file}")
    
    if args.gc:
        print("→ GC content requested")
    if args.reverse:
        print("→ Reverse complement requested")
    if args.translate:
        print("→ Translation requested")
    if args.codon_usage:
        print("→ Codon usage requested")
    
    record = SeqIO.read(args.file, "fasta")
    sequence = str(record.seq)
    print(f"Sequence loaded: {sequence}")
    
    if args.gc:
        gc = GC_content_counter(sequence)
        results.append(f"GC content: {gc}%")
        print(f"GC content: {gc}%")
    
    if args.reverse:
        reverse = reverse_complement(record.seq)
        results.append(f"Reverse complement: {reverse}")
        print(f"Reverse complement: {reverse}")

    if args.translate:
        proteinseq = translate_dna(record.seq)
        results.append(f"Protein sequence: {proteinseq}")
        print(f"Protein sequence: {proteinseq}")

    if args.codon_usage:
        usage = codon_usage_table(sequence) #returns a counter object with codon and number of times it appears, similar to a dictionary object
        #keys = codon, value = frequency count
        pairs = list(usage.items()) #returns a list of tuples where codon and count is in the same indice e.g. (ATG, 1)

        if args.sort == 'alpha':
            pairs.sort(key=lambda x: x[0]) #x is each tuple. [0] is the codon, so this is sorting from A <- Z
            
        elif args.sort == 'count':
            pairs.sort(key=lambda x: x[1], reverse=True) #x is each tuple, [1] is the frequency count, so this is sorting from highest to lowest (reverse = TRUE)

        results.append("Codon usage: ")
        print(f"Codon usage: ") 

        for codon, count in pairs:
            results.append(f"{codon:<3} : {count:>3}") #<3 means codon is left aligned, width 3, >3 means count is right aligned, width 3
            print(f"{codon:<3} : {count:>3}")
        
        if args.plot:
            codons = [c for c, _ in pairs]
            counts = [n for _, n in pairs]

            codonplot = plt.subplot()

            p = codonplot.bar(codons, counts)

            codonplot.tick_params('x', rotation = 45)
            codonplot.set(ylabel='Count', xlabel = 'Codon', title='Codon Usage')
            codonplot.bar_label(p, label_type = 'center')
            plt.savefig(args.plot)
            print(f"Codon usage plot saved to {args.plot}")
        
        if args.csv and args.codon_usage:
            with open(args.csv, 'w', newline='') as f:
                writer = csv.writer(f)
                writer.writerow(['Codon', 'Count'])
                for codon, count in pairs: # use the sorted pairs
                    writer.writerow([codon, count])
            print(f"CSV saved to {args.csv}")
        
        elif args.csv:
            print("You need --codon-usage to export codon counts to CSV.")

    if args.output:
        with open(args.output, 'w') as f:
            for items in results:
                f.write('%s\n' %items)
            print(f"Results saved to {args.output}")
        f.close()

#function that counts the amount of Guanine and Cytosine bases in a DNA sequence
def GC_content_counter(sequence):
    G_content = sequence.count('G')
    C_content = sequence.count('C')
    DNA_length = len(sequence)
    GC_content = ((G_content + C_content) / DNA_length) * 100
    return round(GC_content, 2)

#function that creates a reverse complement of the DNA sequence passed into the code by the user
def reverse_complement(seq_obj):
    reversecomplement = seq_obj.reverse_complement()
    return(reversecomplement)

#function that translates DNA to RNA
def translate_dna(seq_obj):
    DNAtranslation = seq_obj.translate()
    return(DNAtranslation)

def codon_usage_table(dna_sequence):
    codons = []
    for i in range(0, len(dna_sequence), 3):
        slice = dna_sequence[i:i+3]
        codons.append(slice)
    count = Counter(codons)
    return(count)

#this code runs the main function if the code is executed directly
if __name__ == '__main__':
    main()