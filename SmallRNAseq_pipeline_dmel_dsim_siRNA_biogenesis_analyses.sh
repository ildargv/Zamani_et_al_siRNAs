#Analysis of strandness of siRNA duplexes originating from cisNATS


#Run Rscript to combine both strands of siRNA
#This script collapses realbed2 into duplexes by matching collapsed 5' ends from both strands
module load r/4.5.1
for i in `ls *rpm.2024.realbed2`; do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_16G_4h.sbatch "Rscript $HOME/scripts/cisNAT/srs_duplex_combination.R $i"; done

#Run quantification for cisNAT siRNAs
module load r/4.5.1
for i in `ls *.duplexes.tsv`; do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "Rscript $HOME/scripts/cisNAT/cisNAT_duplex_quantification.R $i /projects/rps/cgsb/gainetdinov/ig/lai/clusters/3utrs_synt.000.txt dmel"; done

rm *.err *.out *.bsub


#Analysis of siRNAs originating from hpRNA fully complementary region

#Get sequences of hpRNAs with getFASTA from bed file of hpRNA coordinates
#module load bioinformatics/20251223
#Run on laptop


#Flip 4th and 5th columns of bed files to get correct names for bedtools getfasta
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$5,$4,$6,$7,$8}' dsim_final_testis_hprnas_new.bed > Dsim_hpRNA_taiya.bed

bedtools getfasta -fi /Users/henry/Gainetdinov\ Lab\ Dropbox/Henry\ Moukheiber/ildar_Lai_siRNA/0_genomes/dsim_v3/Drosophila_simulans_v3.fa -bed Dsim_hpRNA_taiya.bed -fo Dsim_hpRNAs_sequence.fa -name
bedtools getfasta -fi /Users/henry/Gainetdinov\ Lab\ Dropbox/Henry\ Moukheiber/ildar_Lai_siRNA/0_genomes/dmel/dm6.46.59.fa -bed Dmel_known_hairpins.bed -fo Dmel_hpRNAs_sequence.fa -name

#Run R script to find perfectly complementary regions
Rscript hpRNA_duplex_identification.R Dsim_hpRNAs_sequence.fa
Rscript hpRNA_duplex_identification.R Dmel_hpRNAs_sequence.fa

#Run RNAfold on the hpRNA sequences (optional)
RNAfold -i Dsim_hpRNAs_sequence.fa -o .
RNAfold -i Dmel_hpRNAs_sequence.fa -o .
mv *.ps rnafold/
mv *.fold rnafold/


#Quantify siRNA abundance from perfect hpRNA duplexes
module load r/4.5.1
for i in `ls *.duplexes.tsv`; do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "Rscript $HOME/scripts/cisNAT/hpRNA_duplex_quantification.R $i dsim"; done

#Make strand ratio histograms (cisNAT and hpRNA)
sbatch -c4 -t1:00:00 --mem=128G --account=torch_pr_129_general --wrap="module load r/4.5.1; Rscript $HOME/scripts/cisNAT/histogram_script_dsim.R"
sbatch -c4 -t1:00:00 --mem=128G --account=torch_pr_129_general --wrap="module load r/4.5.1; Rscript $HOME/scripts/cisNAT/histogram_script_dmel.R"

#Plot 5p vs 3p abundance of siRNAs from hpRNA duplexes
#Run in interactive
module load r/4.5.1
sbatch -c8 -t6:00:00 --mem=128G --account=torch_pr_129_general --wrap="sleep infinity"
#Rscript $HOME/vscode/cisNAT/hpRNA_comp_quant_figures.R
Rscript $HOME/vscode/cisNAT/cisNAT_hpRNA_comp_quant_figures.R
#or batch job
/projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_128G_4h.sbatch "Rscript $HOME/scripts/cisNAT/cisNAT_hpRNA_comp_quant_figures.R"



#seqlogo analysis
#Get combined duplexes from wt and ago
sbatch -c12 -t1:00:00 --mem=80G --account=torch_pr_129_general --wrap="module load r/4.5.1; Rscript $HOME/scripts/cisNAT/export_wt_ago_duplexes_for_seqlogo.R dsim"

#Get fasta files from bed files
module load bioinformatics/20260224
for i in $(find . -maxdepth 1 -name "*wt_ago2*duplexes.bed" -or -name "*wt_ago2*strand.bed"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bedtools getfasta -name -s -fi /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3.fa -bed $i -fo ${i/.bed/.fa}"; done

#seqlogo from fasta files
for i in $(find . -maxdepth 1 -name "*wt_ago2*duplexes.fa" -or -name "*wt_ago2*strand.fa"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "Rscript $HOME/scripts/cisNAT/generate_seqlogo_fasta.R $i"; done


##Gather siRNAs from bulged regions in hpRNA (overlaps hpRNA but not perfectly complementary regions)
module load bioinformatics/20260224
bedtools subtract -a Dsim_hpRNA_taiya.bed -b Dsim_hpRNAs_sequence_hpRNA_duplexes.bed > Dsim_hpRNA_non_complementary.bed

#Intersect with realbed2 files to get siRNAs from bulged regions
for i in $(find ../ -maxdepth 1 -name "*rpm.2024.realbed2"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bedtools intersect -a $i -b Dsim_hpRNA_non_complementary.bed -wa > ${i/.realbed2/.hpRNA_non_complementary.realbed2}"; done

#Rscript to merge replicates
sbatch -c8 -t6:00:00 --mem=64G --account=torch_pr_129_general --wrap="module load r/4.5.1; Rscript $HOME/scripts/cisNAT/hpRNA_bulged_regions_reads.R wt_hpRNA_non_complementary.realbed2 ago2_hpRNA_non_complementary.realbed2"


#getFasta

bedtools getfasta -name -s -fi /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3.fa -bed wt_hpRNA_non_complementary.realbed2 -fo wt_hpRNA_non_complementary_merged.fa
bedtools getfasta -name -s -fi /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3.fa -bed ago2_hpRNA_non_complementary.realbed2 -fo ago2_hpRNA_non_complementary_merged.fa

#make seqlogo from fasta files
module load r/4.5.1
for i in $(find . -maxdepth 1 -name "*non_complementary_merged.fa"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "Rscript $HOME/scripts/cisNAT/generate_seqlogo_fasta.R $i"; done




##Make scatter plot of wt/ago2 with points colored by delG(4nt plus strand)-delG(4nt minus strand)


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!Get ddG for 4mers at 5 ends of GFP siRNAs!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#get ddG for all possible 4mers
python make.4mers.py > 4_mers.txt
make.4mers.py:
from itertools import product
a = [''.join(c) for c in product('AGCU', repeat=4)]
print('\n'.join(a))

#$caluclate dG for each 4mer
module bioinformatics/20260224
for i in $(find . -maxdepth 1 -name "4_mers.txt"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_1G_6h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}{target=\"\";guide=toupper(\$1);for (j=length(guide);j>=1;j--){if(substr(guide,j,1)==\"A\"){target=target\"U\"};if(substr(guide,j,1)==\"U\"){target=target\"A\"};if(substr(guide,j,1)==\"G\"){target=target\"C\"};if(substr(guide,j,1)==\"C\"){target=target\"G\"}}; print \">\"\$1; print guide\"NNN\"target}' $i | RNAfold --noPS -T 18 > $i.RNAfoldNNN"; done
#merge 4mers
awk 'BEGIN{FS=OFS="\t"}(FNR%3==1){name=substr($1,2);getline;getline;n=split($1,en,"(");print name"\t"substr(en[n],1,length(en[n])-1)}' *.RNAfoldNNN > 4_mers.RNAfoldNNN.txt

#Columns in 4_mers.RNAfoldNNN.txt: 4mer, dG

#R script to export bedfile with wt/ago2 ratio
sbatch -c4 -t1:00:00 --mem=32G --account=torch_pr_129_general --wrap="module load r/4.5.1; Rscript $HOME/scripts/cisNAT/export_wt_ago_duplexes_for_ddG.R dsim"

#getFasta for ddG calculation
module load bioinformatics/20260224
for i in $(find . -maxdepth 1 -name "*wt_ago2*ratio*.bed"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bedtools getfasta -name -s -fi /projects/rps/cgsb/gainetdinov/ig/lai/genomes/dsim_v3/Drosophila_simulans_v3.fa -bed $i -fo ${i/.bed/.fa}"; done

#R script to calculate ddG and plot wt/ago2 plus vs wt/ago2 minus with points colored by ddG
module load r/4.5.1
for i in $(find . -maxdepth 1 -name "*wt_ago2*ratio*.fa"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "Rscript $HOME/scripts/cisNAT/plot_ddg_wt_ago2.R $i 4_mers.RNAfoldNNN.txt"; done