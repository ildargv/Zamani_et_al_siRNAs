#scatters
files<-list.files(path = '.', pattern = "all_new.col$")

for (f in 1:length(files)){
  d<-read.table(files[f] ,sep='\t',header=F,dec='.', stringsAsFactors=F)
  results<-data.frame(sirna="sequence",wt=0, dcr2=0,locations=0,
                      simple_low=".",
                      bookend=".",
                      cisnat_3UTR=".",
                      cisnat_5UTR=".",
                      cisnat_antisense_genebody=".",
                      cisnat_complex=".",
                      cisnat_hpRNA_target=".",
                      cisnat_intronic=".",
                      cisnat_TE_siRNA=".",
                      cisnat_transNAT_target=".",
                      cisnat_unsure=".",
                      gene=".",
                      hprna=".",
                      ncrna=".",
                      lncRNA=".",
                      miRNA=".",
                      rmsk=".",
                      annot=".",details=".")
  for (sirna in c(1:length(d[,1]))){
    ab<-as.numeric(unlist(strsplit(d[sirna,2],split = "-"),use.names=FALSE))
    annot<-(unlist(strsplit(d[sirna,3],split = ","),use.names=FALSE))[-1]
    annotu<-unique(unlist(strsplit(d[sirna,3],split = ","),use.names=FALSE))[-1]
    annotnum<-c()
    for (i in 1:length(annotu)){annotnum[i]=length(annot[annot==annotu[i]])}
    dat<- (data.frame(annotu,annotnum))
    simple_low="."
    bookend="."
    cisnat_3UTR="."
    cisnat_5UTR="."
    cisnat_antisense_genebody="."
    cisnat_complex="."
    cisnat_hpRNA_target="."
    cisnat_intronic="."
    cisnat_TE_siRNA="."
    cisnat_transNAT_target="."
    cisnat_unsure="."
    gene="."
    hprna="."
    ncrna="."
    lncRNA="."
    miRNA="."
    rmsk="."
    for (i in 1:length(annotu))
    {
      if (dat[i,1]=="simple_low")
      {
        simple_low="simple_low"
      }
      if (dat[i,1]=="bookend")
      {
        bookend="bookend"
      }
      if (dat[i,1]=="gene")
      {
        gene="gene"
      }
      if (dat[i,1]=="hprna")
      {
        hprna="hprna"
      }
      if (dat[i,1]=="ncrna")
      {
        ncrna="ncrna"
      }
      if (dat[i,1]=="lncRNA")
      {
        lncRNA="lncRNA"
      }
      if (dat[i,1]=="miRNA")
      {
        miRNA="miRNA"
      }
      if (dat[i,1]=="rmsk")
      {
        rmsk="rmsk"
      }
      if (dat[i,1]=="cisnat-3UTR")
      {
        cisnat_3UTR="cisnat-3UTR"
      }
      if (dat[i,1]=="cisnat-5UTR")
      {
        cisnat_5UTR="cisnat-5UTR"
      }
      if (dat[i,1]=="cisnat-antisense_genebody")
      {
        cisnat_antisense_genebody="cisnat-antisense_genebody"
      }
      if (dat[i,1]=="cisnat-complex")
      {
        cisnat_complex="cisnat-complex"
      }
      if (dat[i,1]=="cisnat-hpRNA_target")
      {
        cisnat_hpRNA_target="cisnat-hpRNA_target"
      }
      if (dat[i,1]=="cisnat-intronic")
      {
        cisnat_intronic="cisnat-intronic"
      }
      if (dat[i,1]=="cisnat-TE_siRNA")
      {
        cisnat_TE_siRNA="cisnat-TE_siRNA"
      }
      if (dat[i,1]=="cisnat-transNAT_target")
      {
        cisnat_transNAT_target="cisnat-transNAT_target"
      }
      if (dat[i,1]=="cisnat-unsure")
      {
        cisnat_unsure="cisnat-unsure"
      }
}
    
    results<-rbind(results,c(d[sirna,1] ,ab[1],ab[2],ab[3],
                             simple_low,
                             bookend,
                             cisnat_3UTR,
                             cisnat_5UTR,
                             cisnat_antisense_genebody,
                             cisnat_complex,
                             cisnat_hpRNA_target,
                             cisnat_intronic,
                             cisnat_TE_siRNA,
                             cisnat_transNAT_target,
                             cisnat_unsure,
                             gene,
                             hprna,
                             ncrna,
                             lncRNA,
                             miRNA,
                             rmsk,
                             d[sirna,3],d[sirna,4] ))
    
  }
  results<-results[2:length(results[,1]),]
  
  write.table(results, file=paste0(files[f],".xls"),sep='\t',dec='.', quote = F, col.names = F, row.names = F)
  
}
