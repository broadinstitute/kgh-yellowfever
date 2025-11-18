#new file for dealing with yfv
library(ggtree)
library(ape) 
library(data.table)
library(phangorn) #to midpoint
library(ggplot2)
library(patchwork) #to put together plots
library(lubridate)

setwd("/Users/tbrockfi/projects/sl_metagenomics/yfv")

#generate datasets if necessary 
if(!file.exists("raw_data/yfv_25nov5_all_contextual.fasta") | !file.exists("raw_data/yfv_25nov5_all_metadata.tsv")){
  #read in the ncbi metadata curated from nextstrain 
  all_yfv_ncbi = data.table(read.delim("raw_data/nextstrain_raw_ncbi_metadata.tsv"))
  all_yfv_ncbi$accession_clean = sub("\\..*$", "", all_yfv_ncbi$Accession)
  filtered_yfv_ncbi = all_yfv_ncbi[Length > 9775 & Is.Lab.Host != "true" & Isolate.Collection.date != "" & Geographic.Location != "",]
  
  #download complete genome set
  complete_genomes = read.GenBank(filtered_yfv_ncbi$Accession, chunk.size=200)

  #create a master metadata table 
  useable_metadata = filtered_yfv_ncbi[,.(Accession, Virus.Name, Isolate.Collection.date, Geographic.Location)]
  useable_metadata$country = gsub("[^A-Za-z]", "", sub("[,:].*$", "", useable_metadata$Geographic.Location))
  useable_metadata$strain = paste(useable_metadata$Accession, useable_metadata$country, useable_metadata$Isolate.Collection.date, sep="|")
  useable_metadata = useable_metadata[,.(Accession,strain,Virus.Name,Isolate.Collection.date,country)]
  colnames(useable_metadata) = c("current_name","strain","virus","date","country")
  useable_metadata = rbind(useable_metadata, data.table(current_name="sample1",
                                                        strain="sample1|SierraLeone|2024-11-13", 
                                                        virus="Yellow fever virus",
                                                        date="2025-11-13",
                                                        country="SierraLeone"))
  write.table(useable_metadata[,-1], "raw_data/yfv_25nov5_all_metadata.tsv", sep="\t",quote=FALSE,row.names=FALSE)
  
  #combine them into one fasta with useable names
  sierra_leone_genome = ape::read.dna("raw_data/yfv_25oct14_sl_genome.fasta", format="fasta")
  yfv_complete_genomes = append(complete_genomes, list(sample1 = sierra_leone_genome))
  names(yfv_complete_genomes) = useable_metadata$strain[match(names(yfv_complete_genomes), useable_metadata$current_name)]
  write.dna(yfv_complete_genomes, "raw_data/yfv_25nov5_all_contextual.fasta", format = "fasta", nbcol = -1, colsep = "")
}

#otherwise read the existing data
complete_metadata = data.table(read.delim("raw_data/yfv_25nov5_all_metadata.tsv", sep="\t"))
yfv_complete_genomes = ape::read.dna("raw_data/yfv_25nov5_all_contextual.fasta", format = "fasta")

#after running nextclade,filter for just those in clade IV or V
nextclade_assignments = data.table(read.csv("nextclade_assignment/output/nextclade.csv", sep=";"))
clades_iv_v = nextclade_assignments[clade == "Clade IV" | clade == "Clade V",]
clades_iv_v_names = clades_iv_v$seqName

clades_iv_v_genomes = yfv_complete_genomes[names(yfv_complete_genomes) %in% clades_iv_v_names]
clades_iv_v_metadata = complete_metadata[strain %in% clades_iv_v_names,]
write.dna(clades_iv_v_genomes, "working_data/yfv_25nov5_clades_contextual.fasta", format = "fasta", nbcol = -1, colsep = "")
write.table(clades_iv_v_metadata, "working_data/yfv_25nov5_clades_metadata.tsv", sep="\t",quote=FALSE,row.names=FALSE)

#### further select genomes for beast run based on clade membership near SL sample
main_tree = read.tree("working_data/iqtree/clades_iv_v_tt.nwk")
beast_names = extract.clade(main_tree, node = 113)$tip.label
beast_names = extract.clade(main_tree, node = 103)$tip.label

beast_genomes = yfv_complete_genomes[names(yfv_complete_genomes) %in% beast_names]
write.dna(beast_genomes, "working_data/beast/yfv_25nov12_beast_large.fasta", format = "fasta", nbcol = -1, colsep = "")

##### FIGURE 1A:  coverage plot #####
yfv_coverage = data.table(read.delim("raw_data/02-03-24-855.lF02.M559C.1-11089.coverage_plot.txt",header = FALSE))
mean_cov = mean(yfv_coverage$V3)
range_cov = c(min(yfv_coverage$V3), max(yfv_coverage$V3))
fig1a = ggplot(yfv_coverage, aes(x=V2, y=V3)) + geom_line() + theme_bw() + 
  scale_x_continuous(breaks = c(0,2500,5000,7500,10000),
                     labels = c(0,2500,5000,7500,10000)) + 
  labs(x = "Genome Position (nt)", y = "Reads") + 
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        text = element_text(size =14,colour = "black"),
        axis.text.x = element_text(size=14,colour = "black"),
        axis.text.y = element_text(size=14,colour = "black"),
        legend.text=element_text(size=14),
        axis.line = element_line())


##### FIGURE 1B:  clades IV and V ML tree #####
tree_metadata = clades_iv_v_metadata[clades_iv_v[,.(seqName, clade)], on=.(strain=seqName)]
tree_metadata$big_tree_color = tree_metadata$clade
tree_metadata[strain == "sample1|SierraLeone|2024-11-13",]$big_tree_color = "OTHER"
tree_metadata$country = factor(tree_metadata$country,
                               levels = unique(c(c("Senegal", "Netherlands", "SierraLeone", "Nigeria"), tree_metadata$country)))
#midpoint root the tree and seperate the clades
main_tree = read.tree("working_data/iqtree/clades_iv_v_tt.nwk")
main_tree = phangorn::midpoint(main_tree)
main_tree = groupClade(main_tree, c(97, 98))
default_order = get_taxa_name(ggtree(main_tree))
custom_order = c(rev(default_order[1:27]), default_order[28:44], rev(default_order[45:67]), default_order[68:74])
custom_order = c(custom_order[1:52], rev(custom_order[53:66]), custom_order[67:74])
rotated_tree = ape::rotateConstr(main_tree, custom_order)

fig1b = ggtree(rotated_tree, ladderize=FALSE, size=1, aes(color=group)) %<+% tree_metadata + geom_tippoint(aes(color=big_tree_color), size = 1.2) + 
  theme(legend.position = "none",
        legend.text = element_text(size = 14),               
        legend.title = element_text(size = 14)) + #geom_text2(aes(label = node), hjust=-0.3) + 
  scale_color_manual(values = c("0" = "firebrick", "1" = "black", "2"="grey",
                                "Clade IV" ="grey","Clade V"="black", "OTHER"="red")) +
  #geom_treescale(x = 0, y = 30, width = 0.02, color = "black",linesize=1, fontsize=5) + #scale_y_reverse() + 
  geom_hilight(node=121, color='grey65', type="rect",extend=0.005,alpha=0,linewidth = 0.8,linetype="dotted") +
  annotate("text", x = 0.01, y = 67, label = "Clade IV", size = 5,  vjust = 0, color="grey") + 
  annotate("text", x = 0.01, y = 45, label = "Clade V", size = 5,  vjust = 0, color="black") + 
  annotate("text", x = 0.01, y = 31, label = "200 substitutions", size = 5,  vjust = 0, color="black", hjust=0.5) + 
  geom_segment(aes(x = 0, xend = (200/10682), y = 30, yend = 30), color = "black", size = 1)



##### FIGURE 1C: zoomed-in ML tree #####
zoomed_in_tree = extract.clade(main_tree, 121)
root_to_mrca = zoomed_in_tree$edge.length[which(zoomed_in_tree$edge[,1]==28 & zoomed_in_tree$edge[,2]==33)]
sister_stem_branch = (zoomed_in_tree$edge.length[which(zoomed_in_tree$edge[,1]==33 & zoomed_in_tree$edge[,2]==34)])/2 + root_to_mrca
sample_branch = (zoomed_in_tree$edge.length[which(zoomed_in_tree$edge[,1]==33 & zoomed_in_tree$edge[,2]==6)])/2 + root_to_mrca
fig1c = ggtree(zoomed_in_tree, size=1) %<+% tree_metadata + geom_tippoint(aes(color = country), size = 2) +
  labs(color=NULL) +  
  theme(legend.position = c(0.4, 0.7),
        panel.border = element_rect(colour = "grey65", fill = NA, linewidth = 1.2, linetype="dotted"),
        legend.text = element_text(size = 14),               
        legend.title = element_text(size = 14)) + 
  scale_color_manual(values = c("Senegal"="pink","Netherlands" = "violet", "Nigeria" = "firebrick", "SierraLeone" ="red"),
                     labels = c("Netherlands" = "Netherlands", "Nigeria" = "Nigeria", "Senegal"="Senegal","SierraLeone" ="Sierra Leone")) + 
  geom_label(aes(y=6.1,x=sample_branch, label="57 muts"), fill='lightblue') +
  geom_label(aes(y=8.9,x=sister_stem_branch, label="38 muts"), fill='lightblue') 
  

  
##### Figure 1D: gene annotation #####
yfv_genemap = read.delim("~/projects/sl_metagenomics/yfv/raw_data/yfv_genemap.gff", header=FALSE, comment.char="#")[-1,c(4,5,9)]
colnames(yfv_genemap) = c("start", "end", "gene_name")
yfv_genemap$gene_name = gsub("gene_name=","",yfv_genemap$gene_name)
yfv_genemap$midpoint = yfv_genemap$start + (yfv_genemap$end - yfv_genemap$start)/2
fig1d = ggplot(yfv_genemap) +
  geom_segment(aes(x = 0, xend = 10682, y = 0.25, yend = 0.25),
               color = "black", size = 0.8) + 
  geom_rect(aes(xmin = start, xmax = end, ymin = 0, ymax = 0.5, fill = gene_name),
            color = "black") +
  scale_fill_manual(values = c(
    "C" = "#8DD3C7",
    "M" = "#FFFFB3",
    "E" = "#BEBADA",
    "NS1" = "#FB8072",
    "NS2a" = "#80B1D3",
    "NS2b" = "#FDB462",
    "NS3" = "#B3DE69",
    "NS4a" = "#D9D9D9",
    "2K" = "#BC80BD",
    "NS4b" = "#CCEBC5",
    "RdRPol" = "#FFED6F"
  )) + 
  geom_text(
    data = yfv_genemap, 
    aes(x = midpoint, y = 0.25, label = gene_name, vjust = c(0.5,0.5,0.5,0.5,0.5,2.1,0.5,2.1,2.1,0.5,0.5),
        hjust = c(0.5,0.5,0.5,0.5,0.5,0.5,0.5,0.7,0,0.5,0.5)),
    inherit.aes = FALSE,size = 5) + 
  geom_segment(aes(x = 4416, xend = 4416, y = 0.5, yend = 1),
               linetype = "dashed", color = "black", size = 0.8) +
  annotate("text", x = 4416, y = 1.2, label = "N79S", size = 5,  vjust = 0) +
  geom_segment(aes(x = 6113, xend = 6113, y = 0.5, yend = 1),
               linetype = "dashed", color = "black", size = 0.8) +
  annotate("text", x = 6113, y = 1.2, label = "V515I", size = 5, vjust = 0) +
  geom_segment(aes(x = 9569, xend = 9569, y = 0.5, yend = 1),
               linetype = "dashed", color = "black", size = 0.8) +
  annotate("text", x = 9569, y = 1.2, label = "A643V", size = 5, vjust = 0) +
  geom_segment(aes(x = 10368, xend = 10368, y = 0.5, yend = 1),
               linetype = "dashed", color = "black", size = 0.8) +
  annotate("point", x = 10368, y = 1.3, shape=25, size = 4, fill="black") +
  scale_y_continuous(name=NULL, breaks = NULL, limits = c(-0.5, 1.6)) +
  scale_x_continuous(name =NULL, breaks=NULL, expand = c(0, 0),
                     limits = c(0, 10862)) + 
  theme(text = element_text(size =14,colour = "black"),
        axis.text.x = element_text(size=14,colour = "black"),
        axis.text.y = element_text(size=14,colour = "black"),
        panel.grid = element_blank(), legend.position = "none",
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA)) 



##### Figure 2A: beast tree #####
all_beast_trees = read.nexus("working_data/beast/yfv_25nov12_beast_aln.trees")
mcc_beast_tree = read.nexus("working_data/beast/yfv_25nov12_beast_MCC.tree")
display_beast_tree = extract.clade(mcc_beast_tree, 40)
sample_mrca = unname(sapply(all_beast_trees[ceiling(length(all_beast_trees)*0.1):length(all_beast_trees)], 
                            function(x){return(-x$edge.length[x$edge[,2] == which(x$tip.label == "sample1|SierraLeone|2024-11-13")])}))

date_decimal(2024.866+median(sample_mrca))
date_decimal(2024.866+quantile(sample_mrca, 0.025))
date_decimal(2024.866+quantile(sample_mrca, 0.975))
mrca_density = density(sample_mrca)
sample_mrca_data = data.table(x = mrca_density$x, y=(mrca_density$y*15)) #y=(mrca_density$y*15)+2)
#sample_mrca_data = sample_mrca_data[x>quantile(sample_mrca, 0.025) & x<quantile(sample_mrca, 0.975),]
fig2a = ggtree(display_beast_tree, size=1.1)  %<+% tree_metadata + 
  geom_vline(xintercept=c(-60, -50, -40, -30, -20, -10, 0),linetype="dotted") + 
  geom_tippoint(aes(color = country), size = 3)+ 
  labs(color=NULL) +
  theme_tree2(axis.text.x = element_text(size = 14, colour="black"), 
              legend.position = c(0.1,0.7),
              legend.text = element_text(size = 14)) + 
  scale_color_manual(values = c("Netherlands" = "violet", "Nigeria" = "firebrick", "Senegal"="pink","SierraLeone" ="red"),
                     labels = c("Netherlands" = "Netherlands", "Nigeria" = "Nigeria", "Senegal"="Senegal","SierraLeone" ="Sierra Leone")) +
  scale_x_continuous(breaks = c(-50, -40, -30, -20, -10, 0),
                     labels = c(1975, 1985, 1995, 2005, 2015, 2025),
                     limits = c(-55,0)) + 
  scale_y_continuous(limits=c(0,4.5), expand = c(0,0)) 
fig2a = fig2a %>% collapse(node=35) + 
  geom_point2(aes(subset=(node==35)), shape=23, size=6, fill='pink')
fig2a = fig2a %>% collapse(node=29) + 
  geom_point2(aes(subset=(node==29)), shape=23, size=6, fill='firebrick')
fig2a = revts(fig2a) 
fig2a = fig2a + geom_area(data = sample_mrca_data, aes(x = x, y = y),
                            inherit.aes = FALSE, linewidth=1, color="lightblue", fill="lightblue", alpha=0.4)



fig1_top =  plot_spacer() + fig1a + plot_layout(widths = c(0.02, 1))
fig1_middle = fig1b + fig1c + plot_layout(widths = c(2, 1))
fig1_bottom = plot_spacer() + fig1d + plot_layout(widths = c(0.001, 1))
fig1 = fig1_top /fig1_middle / fig1_bottom + plot_layout(heights = c(1, 5, 1))
ggsave("working_data/plots/fig1.png", plot = fig1, width = 10, height = 8)

ggsave("working_data/plots/fig2.png", plot = fig2a, width = 10, height = 3)


