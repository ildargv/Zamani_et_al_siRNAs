
ctrl<-read.table("all.setup.dm_dcr2_be.deseq2",sep='\t',header=F,dec='.', stringsAsFactors=F,quote = "")
ctrl<-ctrl[!is.na( ctrl[,7]),c(1,3,7)]

cisnats_n_hprnas<-read.table("dmel_final_testis_cisnats_n_hprnas_new.genes.txt",sep='\t',header=F,dec='.', stringsAsFactors=F,quote = "")
dG<-read.table("4mers.dG.Ts.txt",sep='\t',header=F,dec='.', stringsAsFactors=F,quote = "")

files<-list.files(path = '.', pattern = "dmel.all_targets.0.xls$", full.names = T)
for (f in 1:length(files)){
  dcr_raw<-read.table(files[f],sep='\t',header=F,dec='.', stringsAsFactors=F,quote = "")
  dcr<-dcr_raw[!(dcr_raw[,2] %in% unique(cisnats_n_hprnas[,12])),]
  for (mtch in unique(dcr[,29]))
  {
    genes_dcr<-c()
    genes_dcr_fc<-c()
    genes_dcr_p<-c()
    genes_dcr_sirna_ab<-c()
    genes_dcr_sirna_num<-c()
    genes_dcr_sirna<-c()
    genes_dcr_sirna_dg<-c()
    genes_dcr_sirna_dg1<-c()
    genes_dcr_sirna_dg2<-c()
    genes_dcr_sirna_dg3<-c()
    gene_num_dcr=0
    for (gene in unique(dcr[dcr[,29]==mtch,2])){
      use=1
      for (pairing in unique(dcr[dcr[,2]==gene,29])){
        if (pairing>mtch){use=0}
      }
      if (use==1){
        gene_num_dcr=gene_num_dcr+1
        genes_dcr[gene_num_dcr]=gene
        genes_dcr_fc[gene_num_dcr]<-unique(dcr[dcr[,2]==gene,3])
        genes_dcr_p[gene_num_dcr]<-unique(dcr[dcr[,2]==gene,4])
        sirnas=unique(dcr[dcr[,2]==gene & dcr[,29]==mtch,5])
        if (length(sirnas)>0)
        {for (sirna in sirnas){
          genes_dcr_sirna[gene_num_dcr]<-paste0(genes_dcr_sirna[gene_num_dcr],"\t",unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,29]),",",unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,5]),",",unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,7]),unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,26]),unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,27]),unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,28]))
        }}
        genes_dcr_sirna_dg[gene_num_dcr]<-dG[dG[,1]==substr (sirna,9,12) ,2]
        genes_dcr_sirna_dg1[gene_num_dcr]<-dG[dG[,1]==substr (sirna,2,5) ,2]
        genes_dcr_sirna_dg2[gene_num_dcr]<-dG[dG[,1]==substr (sirna,5,8) ,2]
        genes_dcr_sirna_dg3[gene_num_dcr]<-dG[dG[,1]==substr (sirna,13,16) ,2]
        genes_dcr_sirna_ab[gene_num_dcr]<-sum (unique(dcr[dcr[,2]==gene & dcr[,29]==mtch,c(2,5,7)])$V7)
        genes_dcr_sirna_num[gene_num_dcr]<-length(sirnas)
      }
    }
    write.table(cbind(genes_dcr,genes_dcr_fc,genes_dcr_p,genes_dcr_sirna_ab,genes_dcr_sirna_num,genes_dcr_sirna), file=paste(files[f],mtch,"targets.txt",sep="."),sep='\t',dec='.', quote = F, append = F, col.names = T, row.names = F)
    
    nosite<- ctrl[which (!(ctrl[,1] %in% genes_dcr)),2]
    pdf (paste(files[f],".",mtch,".pdf",sep=""),width = 10,height = 10)
    plot(ecdf(rep(0,1)), col="NA", lwd=3, xlim=range(-2,2), ylim = c(0,1), ylab =" Cumulative fraction", xlab = "log2 change mut / control", main ="Change in steady-state level of transcripts", cex.lab = 1.5, cex.axis = 1.5, tck = 0.02, xaxs="i", bty ="n", verticals = T, do.points=FALSE)
    lines(ecdf(nosite), col="black", lwd=2, verticals = T, do.points=FALSE)
    
    cols=c("red","orange","yellow","green","cyan","blue","magenta")
    
    num=0
    pv<-c()
    for(abund in c(0,5,10,20,50,100,200)){
      num=num+1
      dat<-genes_dcr_fc[which(genes_dcr_sirna_ab>abund)]
      if (length(dat)>0) {
        lines(ecdf(dat), col=cols[num], lwd=2, verticals = T, do.points=FALSE)
        pv[num]<-ks.test(nosite,dat,alternative = "greater")$p.value
      }
    }
    legend("bottomright",legend = c(paste (">0ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>0)]), round(pv[1], digits = 4), sep=", "),paste (">5ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>5)]), round(pv[2], digits = 4), sep=", "),paste (">10ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>10)]), round(pv[3], digits = 4), sep=", "),paste (">20ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>20)]), round(pv[4], digits = 4), sep=", "),paste (">50ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>50)]), round(pv[5], digits = 4), sep=", "),paste (">100ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>100)]), round(pv[6], digits = 4), sep=", "),paste (">200ppm",length(genes_dcr_fc[which(genes_dcr_sirna_ab>200)]), round(pv[7], digits = 4), sep=", ")),cex=1,lty=rep(1,7), lwd=rep(3,16),col=cols)
    
    dev.off()

    pdf (paste(files[f],".",mtch,".dG.pdf",sep=""),width = 10,height = 10)
    plot(ecdf(rep(0,1)), col="NA", lwd=3, xlim=range(-2,2), ylim = c(0,1), ylab =" Cumulative fraction", xlab = "log2 change mut / control", main ="Change in steady-state level of transcripts", cex.lab = 1.5, cex.axis = 1.5, tck = 0.02, xaxs="i", bty ="n", verticals = T, do.points=FALSE)
    lines(ecdf(nosite), col="black", lwd=2, verticals = T, do.points=FALSE)
    
    cols=c("red","orange","yellow","green","cyan","blue","magenta")
    
    num=0
    pv<-c()
    num=num+1
    dat<-genes_dcr_fc[which(genes_dcr_sirna_dg<(-2))]
    if (length(dat)>0) {
      lines(ecdf(dat), col=cols[num], lwd=2, verticals = T, do.points=FALSE)
      pv[num]<-ks.test(nosite,dat,alternative = "greater")$p.value
    }
    
    num=num+1
    dat<-genes_dcr_fc[which(genes_dcr_sirna_dg>=(-2))]
    if (length(dat)>0) {
      lines(ecdf(dat), col=cols[num], lwd=2, verticals = T, do.points=FALSE)
      pv[num]<-ks.test(nosite,dat,alternative = "greater")$p.value
    }
    
    
    legend("bottomright",legend = c(paste ("<-2",length(genes_dcr_fc[which(genes_dcr_sirna_dg<(-2))]), round(pv[1], digits = 4), sep=", "),paste (">=-2",length(genes_dcr_fc[which(genes_dcr_sirna_dg>=-2)]), round(pv[2], digits = 4), sep=", ")),cex=1,lty=rep(1,7), lwd=rep(3,16),col=cols)
    
    dev.off()
    
  
    pdf (paste(files[f],".",mtch,".dG1.pdf",sep=""),width = 10,height = 10)
    plot(ecdf(rep(0,1)), col="NA", lwd=3, xlim=range(-2,2), ylim = c(0,1), ylab =" Cumulative fraction", xlab = "log2 change mut / control", main ="Change in steady-state level of transcripts", cex.lab = 1.5, cex.axis = 1.5, tck = 0.02, xaxs="i", bty ="n", verticals = T, do.points=FALSE)
    lines(ecdf(nosite), col="black", lwd=2, verticals = T, do.points=FALSE)
    
    cols=c("red","orange","yellow","green","cyan","blue","magenta")
    
    num=0
    pv<-c()
    num=num+1
    dat<-genes_dcr_fc[which(genes_dcr_sirna_dg1<(-2))]
    if (length(dat)>0) {
      lines(ecdf(dat), col=cols[num], lwd=2, verticals = T, do.points=FALSE)
      pv[num]<-ks.test(nosite,dat,alternative = "greater")$p.value
    }
    
    num=num+1
    dat<-genes_dcr_fc[which(genes_dcr_sirna_dg1>=(-2))]
    if (length(dat)>0) {
      lines(ecdf(dat), col=cols[num], lwd=2, verticals = T, do.points=FALSE)
      pv[num]<-ks.test(nosite,dat,alternative = "greater")$p.value
    }
    
    
    legend("bottomright",legend = c(paste ("<-2",length(genes_dcr_fc[which(genes_dcr_sirna_dg1<(-2))]), round(pv[1], digits = 4), sep=", "),paste (">=-2",length(genes_dcr_fc[which(genes_dcr_sirna_dg1>=-2)]), round(pv[2], digits = 4), sep=", ")),cex=1,lty=rep(1,7), lwd=rep(3,16),col=cols)
    
    dev.off()
    
    pdf (paste(files[f],".",mtch,".dG2.pdf",sep=""),width = 10,height = 10)
    plot(ecdf(rep(0,1)), col="NA", lwd=3, xlim=range(-2,2), ylim = c(0,1), ylab =" Cumulative fraction", xlab = "log2 change mut / control", main ="Change in steady-state level of transcripts", cex.lab = 1.5, cex.axis = 1.5, tck = 0.02, xaxs="i", bty ="n", verticals = T, do.points=FALSE)
    lines(ecdf(nosite), col="black", lwd=2, verticals = T, do.points=FALSE)
    
    cols=c("red","orange","yellow","green","cyan","blue","magenta")
    
    num=0
    pv<-c()
    num=num+1
    dat<-genes_dcr_fc[which(genes_dcr_sirna_dg2<(-2))]
    if (length(dat)>0) {
      lines(ecdf(dat), col=cols[num], lwd=2, verticals = T, do.points=FALSE)
      pv[num]<-ks.test(nosite,dat,alternative = "greater")$p.value
    }
    
    num=num+1
    dat<-genes_dcr_fc[which(genes_dcr_sirna_dg2>=(-2))]
    if (length(dat)>0) {
      lines(ecdf(dat), col=cols[num], lwd=2, verticals = T, do.points=FALSE)
      pv[num]<-ks.test(nosite,dat,alternative = "greater")$p.value
    }
    
    
    legend("bottomright",legend = c(paste ("<-2",length(genes_dcr_fc[which(genes_dcr_sirna_dg2<(-2))]), round(pv[1], digits = 4), sep=", "),paste (">=-2",length(genes_dcr_fc[which(genes_dcr_sirna_dg2>=-2)]), round(pv[2], digits = 4), sep=", ")),cex=1,lty=rep(1,7), lwd=rep(3,16),col=cols)
    
    dev.off()
    
    pdf (paste(files[f],".",mtch,".dG3.pdf",sep=""),width = 10,height = 10)
    plot(ecdf(rep(0,1)), col="NA", lwd=3, xlim=range(-2,2), ylim = c(0,1), ylab =" Cumulative fraction", xlab = "log2 change mut / control", main ="Change in steady-state level of transcripts", cex.lab = 1.5, cex.axis = 1.5, tck = 0.02, xaxs="i", bty ="n", verticals = T, do.points=FALSE)
    lines(ecdf(nosite), col="black", lwd=2, verticals = T, do.points=FALSE)
    
    cols=c("red","orange","yellow","green","cyan","blue","magenta")
    
    num=0
    pv<-c()
    num=num+1
    dat<-genes_dcr_fc[which(genes_dcr_sirna_dg3<(-2))]
    if (length(dat)>0) {
      lines(ecdf(dat), col=cols[num], lwd=2, verticals = T, do.points=FALSE)
      pv[num]<-ks.test(nosite,dat,alternative = "greater")$p.value
    }
    
    num=num+1
    dat<-genes_dcr_fc[which(genes_dcr_sirna_dg3>=(-2))]
    if (length(dat)>0) {
      lines(ecdf(dat), col=cols[num], lwd=2, verticals = T, do.points=FALSE)
      pv[num]<-ks.test(nosite,dat,alternative = "greater")$p.value
    }
    
    
    legend("bottomright",legend = c(paste ("<-2",length(genes_dcr_fc[which(genes_dcr_sirna_dg3<(-2))]), round(pv[1], digits = 4), sep=", "),paste (">=-2",length(genes_dcr_fc[which(genes_dcr_sirna_dg3>=-2)]), round(pv[2], digits = 4), sep=", ")),cex=1,lty=rep(1,7), lwd=rep(3,16),col=cols)
    
    dev.off()
    
    
    
    }

  
  #by siRNA num for g2-g20
    mtch=19
    genes_dcr<-c()
    genes_dcr_fc<-c()
    genes_dcr_p<-c()
    genes_dcr_sirna_ab<-c()
    genes_dcr_sirna_num<-c()
    genes_dcr_sirna<-c()
    gene_num_dcr=0
    for (gene in unique(dcr[dcr[,29]==mtch,2])){
      use=1
      for (pairing in unique(dcr[dcr[,2]==gene,29])){
        if (pairing>mtch){use=0}
      }
      if (use==1){
        gene_num_dcr=gene_num_dcr+1
        genes_dcr[gene_num_dcr]=gene
        genes_dcr_fc[gene_num_dcr]<-unique(dcr[dcr[,2]==gene,3])
        genes_dcr_p[gene_num_dcr]<-unique(dcr[dcr[,2]==gene,4])
        sirnas=unique(dcr[dcr[,2]==gene & dcr[,29]==mtch,5])
        if (length(sirnas)>0)
        {for (sirna in sirnas){
          genes_dcr_sirna[gene_num_dcr]<-paste0(genes_dcr_sirna[gene_num_dcr],"\t",unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,29]),",",unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,5]),",",unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,7]),unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,26]),unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,27]),unique(dcr[dcr[,5]==sirna & dcr[,2]==gene,28]))
        }}
        genes_dcr_sirna_ab[gene_num_dcr]<-sum (unique(dcr[dcr[,2]==gene & dcr[,29]==mtch,c(2,5,7)])$V7)
        genes_dcr_sirna_num[gene_num_dcr]<-length(sirnas)
      }
    }
    
    nosite<- ctrl[which (!(ctrl[,1] %in% genes_dcr)),2]
    pdf (paste(files[f],".",mtch,".by_siRNA_num.pdf",sep=""),width = 10,height = 10)
    plot(ecdf(rep(0,1)), col="NA", lwd=3, xlim=range(-2,2), ylim = c(0,1), ylab =" Cumulative fraction", xlab = "log2 change mut / control", main ="Change in steady-state level of transcripts", cex.lab = 1.5, cex.axis = 1.5, tck = 0.02, xaxs="i", bty ="n", verticals = T, do.points=FALSE)
    lines(ecdf(nosite), col="grey", lwd=2, verticals = T, do.points=FALSE)
    
    cols=c("black","green","cyan","purple","magenta")
    
    num=0
    pv<-c()
    for(sirna_num in c(0,1,5,10,20)){
      num=num+1
      dat<-genes_dcr_fc[which(genes_dcr_sirna_num>sirna_num)]
      if (length(dat)>0) {
        lines(ecdf(dat), col=cols[num], lwd=2, verticals = T, do.points=FALSE)
        pv[num]<-ks.test(nosite,dat,alternative = "greater")$p.value
      }
    }
    legend("bottomright",legend = c(paste (">0",length(genes_dcr_fc[which(genes_dcr_sirna_num>0)]), round(pv[1], digits = 4), sep=", "),paste (">1",length(genes_dcr_fc[which(genes_dcr_sirna_num>1)]), round(pv[2], digits = 4), sep=", "),paste (">5",length(genes_dcr_fc[which(genes_dcr_sirna_num>5)]), round(pv[3], digits = 4), sep=", "),paste (">10",length(genes_dcr_fc[which(genes_dcr_sirna_num>10)]), round(pv[4], digits = 4), sep=", "),paste (">20",length(genes_dcr_fc[which(genes_dcr_sirna_num>20)]), round(pv[5], digits = 4), sep=", ")),cex=1,lty=rep(1,7), lwd=rep(3,16),col=cols)
    
    dev.off()

  }
