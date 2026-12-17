#unzip
for i in $(find . -name "*_R1.fastq.gz"); do mv $i .; done
for i in $(ls *gz); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "gzip -d  $i"; done

#trim the adapter
module load cutadapt/4.9
#dcr2-het and dcr2-mut data
for i in $(ls *.fastq); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "cutadapt -a TGGAATTCTCGGGTGCCAAGG  --discard-untrimmed -m 30 --overlap 15 -o ${i/.fastq/.trimmed} $i  1> $i.txt"; done
#ago2-het and ago2-mut data
for i in $(ls *.fastq); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "cutadapt -a AGATCGGAAGAGCACACGTCT  --discard-untrimmed -m 15 --overlap 15 -o ${i/.fastq/.trimmed} $i  1> $i.txt"; done

#UMI:remove duplicates and anything <18nt (dcr2-het and dcr2-mut data only)
for i in $(find . -maxdepth 1 -name "*.trimmed"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(NR%4==1){name=\$1}(NR%4==2){total++;if((substr(\$1,length(\$1)-11,3)==\"GTC\")&&(substr(\$1,length(\$1)-5,3)==\"TAG\")&&(((substr(\$1,4,3)==\"CGA\")&&(substr(\$1,10,3)==\"TAC\"))||((substr(\$1,4,3)==\"ATC\")&&(substr(\$1,10,3)==\"AGT\")))){umis++;if(a[\$1]!=1){nondup++;a[\$1]=1;if(length(\$1)>47){longer18++; print name; print substr (\$1,16,length (\$1)-30);getline; print; getline; print substr (\$1,16,length (\$1)-30)}}}}END{print FILENAME\"\\t\"total\"\\t\"umis\"\\t\"nondup\"\\t\"longer18 > FILENAME\".dup\"}' $i > $i.deUMI.dedup" ; done 
cat *.dup > dedup.txt

#remove rRNA using dmel and dsim rRNA from Silva database
module load bowtie/1.3.1
for i in $(ls *.deUMI.dedup); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bowtie --un $i.x_filter_1mm -k 1 -v 1 /scratch/cgsb/gainetdinov/pipelines/dm6/dsim_dmel_rRNA $i > /dev/null" ; done 

#align with up to 3 tailed nts. Output columns mean the following:
#1-templated smallRNA seq
#2-read count
#3-number of non-templated nucleotides
module load bowtie/1.3.1
for i in $(ls *.x_filter_1mm); do  /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FNR%4==2){a[toupper(\$1)]++}END{for (i in a){print \">\"i\"-\"a[i];print i}}' $i > $i.collapsed.fa; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.collapsed.fa | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t0\"}' > $i.untailedNtailed.index; awk '(FNR%2==1){split(substr(\$1,2),a,\"-\"); print \">\"substr(a[1],1,length(a[1])-1)\"-\"a[2]; print substr(a[1],1,length(a[1])-1)}' $i.un > $i.minus1; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.minus1 | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t1\"}' >> $i.untailedNtailed.index; awk '(FNR%2==1){split(substr(\$1,2),a,\"-\"); print \">\"substr(a[1],1,length(a[1])-1)\"-\"a[2]; print substr(a[1],1,length(a[1])-1)}' $i.un > $i.minus2; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.minus2 | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t2\"}' >> $i.untailedNtailed.index; awk '(FNR%2==1){split(substr(\$1,2),a,\"-\"); print \">\"substr(a[1],1,length(a[1])-1)\"-\"a[2]; print substr(a[1],1,length(a[1])-1)}' $i.un > $i.minus3; bowtie -f -k 1 --un $i.un -v 0 /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.minus3 | awk '{split(\$1,a,\"-\");print a[1]\"\\t\"a[2]\"\\t3\"}' >> $i.untailedNtailed.index"; done


#convert untailedNtailed.index files into rpm files. Output columns mean the following:
#1-coordinates, for multimappers: just one of many
#2-strand
#3-templated sequence
#4-total rpm
#5-rpm with nontemplated nucleotides
for i in $(ls *.untailedNtailed.index); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(\$3==0){nontailed[\$1]+=\$2; all[\$1]=1; alluniq+=\$2}(\$3>0){tailed[\$1]+=\$2;all[\$1]=1; alluniq+=\$2}END{for (r in all){print \"na\\tna\\t\"r\"\\t\"(tailed[r]+nontailed[r])*1000000/alluniq\"\\t\"tailed[r]*1000000/alluniq}}' $i | sort -k4gr > $i.rpm"; done

#align on dm6.46.59 with 18nt+ filter
module load bowtie/1.3.1
for i in $(find . -maxdepth 1 -name "*.rpm"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(length(\$3)>=18){print \">\"\$3\"-\"\$4; print \$3}' $i > $i.18plus.fa; bowtie -f -v 0 -a /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59 $i.18plus.fa | awk '{print \$3\"\\t\"\$4\"\\t\"(\$4+length(\$5))\"\\t\"\$1\"\\t\"\$7+1\"\\t\"\$2}' > $i.18plus.bowtie; awk 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){places[\$4]++}(FNR<NR){\$5=places[\$4];split(\$4,fields,\"-\");\$4=fields[2];\$7=fields[1];print}' $i.18plus.bowtie $i.18plus.bowtie > $i.18plus.realbed2; rm $i.18plus.fa $i.18plus.bowtie "; done
#keep only 20-24nt reads
for i in $(find . -maxdepth 1 -name "*.18plus.realbed2"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(length(\$7)>=20)(length(\$7)<=24)' $i > ${i/.18plus.realbed2/.2024.realbed2} "; done

#make bedgraph for all 5'ends apportioned
for i in $(find . -maxdepth 1 -name "*.realbed2"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(\$6==\"+\"){aplus[\$1,\$2]+=\$4/\$5}(\$6==\"-\"){aminus[\$1,\$3]+=\$4/\$5}END{for (ij in aplus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j\"\\t\"j+1\"\\t\"aplus[ij] };for (ij in aminus) {split(ij,indices,SUBSEP); i=indices[1]; j=indices[2]; print i\"\\t\"j-1\"\\t\"j\"\\t-\"aminus[ij]}}' $i > $i.read_app.bedgraph"; done

#convert bedgraphs to bigWig
for i in $(find . -maxdepth 1 -name "*.bedgraph"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "sort -k1,1 -k2,2n $i > $i.srt; awk '(\$4>0)' $i.srt > $i.plus; awk '(\$4<0)' $i.srt > $i.minus; /projects/rps/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.plus /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59.genome $i.plus.bigWig; /projects/rps/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.minus /projects/rps/cgsb/gainetdinov/pipelines/dm6/dm6.46.59.genome $i.minus.bigWig; rm $i.plus $i.minus; rm $i.srt"; done

#normalization coefficient with miRNAs
module load bowtie/1.3.1
for i in $(ls *.rpm); do  /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '{print \">\"\$4; print \$3}' $i > $i.fa; bowtie -f --norc -k 1 -v 0 dmel.hairpin_dec2023.T $i.fa  | awk '(length(\$5)>17){print \$3\"\\t\"\$4\"\\t\"(\$4+length(\$5))\"\\t\"\$1\"\\t\"\$7+1\"\\t\"\$2\"\\t\"\$5}' | sort -k1,1 > $i.hairpin.bed2; rm $i.fa"; done
for i in $(ls *.hairpin.bed2); do echo $i;  awk 'BEGIN{FS=OFS="\t"}($6=="+"){total+=$4}END{print FILENAME"\t"total}' $i >> all.hairpin.derived.ppm.xls; done
Dcr2_het_rep1	326336
Dcr2_het_rep2	366682
Dcr2_het_rep3	449622

Dcr2_mut_rep1	292196
Dcr2_mut_rep2	355561
Dcr2_mut_rep3	379063