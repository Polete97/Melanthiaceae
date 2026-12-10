library(ape)
library(geiger)
library(phytools)
library(nlme)

setwd("C:/Users/Jaume/Nextcloud/Documents/Pol/Meliantheaceae")

tree <- ape::read.tree(file="melanthiaceaetree/Melanthiaceae.tree")

tree$tip.label[tree$tip.label == "Ammuscaetoxicum"] <- "Amianthium muscitoxicum"
tree$tip.label[tree$tip.label == "Schmacrocarpum"] <- "Schoenocaulon macrocarpum"
tree$tip.label[tree$tip.label == "Schtexanum"] <- "Schoenocaulon texanum"
tree$tip.label[tree$tip.label == "Vmaackii"] <- "Veratrum maackii var. maackii"
tree$tip.label[tree$tip.label == "Vlongebracteum"] <- "Veratrum longibracteatum"
tree$tip.label[tree$tip.label == "Vschindleri"] <- "Veratrum schindleri"
tree$tip.label[tree$tip.label == "Vnigrum"] <- "Veratrum nigrum"
tree$tip.label[tree$tip.label == "Vparviflorum"] <- "Veratrum parviflorum"
tree$tip.label[tree$tip.label == "Vcalifornicum"] <- "Veratrum californicum v. caudatum"
tree$tip.label[tree$tip.label == "Valbum"] <- "Veratrum album"
tree$tip.label[tree$tip.label == "Vlobelianum"] <- "Veratrum lobelianum"
tree$tip.label[tree$tip.label == "Vviride"] <- "Veratrum viride"
tree$tip.label[tree$tip.label == "Vgrandiflorum"] <- "Veratrum grandiflorum"
tree$tip.label[tree$tip.label == "Vstamineum"] <- "Veratrum stamineum"
tree$tip.label[tree$tip.label == "Vfimbriatum"] <- "Veratrum fimbriatum"
tree$tip.label[tree$tip.label == "Vvirginicum"] <- "Veratrum virginicum"
tree$tip.label[tree$tip.label == "Vwoodii"] <- "Veratrum woodii"
tree$tip.label[tree$tip.label == "Toxfontanum"] <- "Toxicoscordion fontanum"
tree$tip.label[tree$tip.label == "Toxfremontii"] <- "Toxicoscordion fremontii"
tree$tip.label[tree$tip.label == "Toxpaniculatum"] <- "Toxicoscordion paniculatum"
tree$tip.label[tree$tip.label == "Toxvenenosum"] <- "Toxicoscordion venenosum"
tree$tip.label[tree$tip.label == "Toxmicranthum"] <- "Toxicoscordion micranthum"
tree$tip.label[tree$tip.label == "Toxgramineum"] <- "Toxicoscordion gramineum"
tree$tip.label[tree$tip.label == "Antelegans"] <- "Anticlea elegans var. glaucus"
tree$tip.label[tree$tip.label == "Antoccidentale"] <- "Anticlea occidentalis"
tree$tip.label[tree$tip.label == "Antvolcanica"] <- "Anticlea volcanica"
tree$tip.label[tree$tip.label == "Stdensum"] <- "Stenanthium densum"
tree$tip.label[tree$tip.label == "Stgramineum"] <- "Stenanthium gramineum"
tree$tip.label[tree$tip.label == "Stleimanthoides"] <- "Stenanthium leimanthoides"
tree$tip.label[tree$tip.label == "Zglaberrimus"] <- "Zigadenus glaberrimus"
tree$tip.label[tree$tip.label == "Chluteum"] <- "Chamaelirium luteum"
tree$tip.label[tree$tip.label == "Chjaponica"] <- "Chionographis japonica"
tree$tip.label[tree$tip.label == "Humbellata"] <- "Heloniopsis umbellata"
tree$tip.label[tree$tip.label == "Hleucantha"] <- "Heloniopsis leucantha"
tree$tip.label[tree$tip.label == "Hkawanoi"] <- "Heloniopsis kawanoi"
tree$tip.label[tree$tip.label == "Horientalisbrev"] <- "Heloniopsis orientalis v. breviscapa"
tree$tip.label[tree$tip.label == "Horientalisflav"] <- "Heloniopsis orientalis var. flavida"
tree$tip.label[tree$tip.label == "Horientalis"] <- "Heloniopsis orientalis"
tree$tip.label[tree$tip.label == "Hkoreana"] <- "Heloniopsis koreana"
tree$tip.label[tree$tip.label == "Htubiflora"] <- "Heloniopsis tubiflora"
tree$tip.label[tree$tip.label == "Ycavalerei"] <- "Ypsilandra cavalerei"
tree$tip.label[tree$tip.label == "Ythibetica"] <- "Ypsilandra thibetica"
tree$tip.label[tree$tip.label == "Hbullata"] <- "Helonias bullata"
tree$tip.label[tree$tip.label == "Xasphodeloides"] <- "Xerophyllum asphodeloides"
tree$tip.label[tree$tip.label == "Xtenax"] <- "Xerophyllum tenax"
tree$tip.label[tree$tip.label == "Pjaponica"] <- "Paris japonica"
tree$tip.label[tree$tip.label == "Ppolyphylla"] <- "Paris polyphylla"
tree$tip.label[tree$tip.label == "Pmairei"] <- "Paris mairei"
tree$tip.label[tree$tip.label == "Pthibeticathibetica"] <- "Paris thibetica"
tree$tip.label[tree$tip.label == "Trcamschatcense"] <- "Trillium camschatcense"
tree$tip.label[tree$tip.label == "Trtschonoskii"] <- "Trillium tschonoskii"
tree$tip.label[tree$tip.label == "Trtaiwanense"] <- "Trillium taiwanense"
tree$tip.label[tree$tip.label == "Trcernuum"] <- "Trillium cernuum"
tree$tip.label[tree$tip.label == "Trerectum"] <- "Trillium erectum"
tree$tip.label[tree$tip.label == "Trflexipes"] <- "Trillium flexipes"
tree$tip.label[tree$tip.label == "Trchloropetalum"] <- "Trillium chloropetalum"
tree$tip.label[tree$tip.label == "Trkurabayashii"] <- "Trillium kurabayashii"
tree$tip.label[tree$tip.label == "Trparviflorum"] <- "Trillium parviflorum"
tree$tip.label[tree$tip.label == "Trluteum"] <- "Trillium luteum"
tree$tip.label[tree$tip.label == "Trmaculatum"] <- "Trillium maculatum"
tree$tip.label[tree$tip.label == "Trviride"] <- "Trillium viride"
tree$tip.label[tree$tip.label == "Trrecurvatum"] <- "Trillium recurvatum"
tree$tip.label[tree$tip.label == "Trgrandiflorum"] <- "Trillium grandiflorum"
tree$tip.label[tree$tip.label == "Trovatum"] <- "Trillium ovatum"
tree$tip.label[tree$tip.label == "Trrivale"] <- "Pseudotrillium rivale"

thibetica_tip <- which(tree$tip.label == "Paris thibetica")
tree <- phytools::bind.tip(
     tree,
     tip.label = "Paris lancifolia",
     where = thibetica_tip,
     position = 0.005,
     edge.length = 0.01
)

paris_pair <- ape::read.tree(text = "('Paris quadrifolia':0.01,'Paris incompleta':0.01):0.01;")
paris_mrca <- ape::getMRCA(tree, c("Paris japonica", "Paris polyphylla", "Paris mairei", "Paris thibetica"))
tree <- ape::bind.tree(tree, paris_pair, where = paris_mrca, position = 0.005)
tree$tip.label[tree$tip.label == "'Paris quadrifolia'"] <- "Paris quadrifolia"
tree$tip.label[tree$tip.label == "'Paris incompleta'"] <- "Paris incompleta"

trillium_mrca <- ape::getMRCA(tree, grep("^Trillium ", tree$tip.label, value = TRUE))
tree <- phytools::bind.tip(
     tree,
     tip.label = "Trillium undulatum",
     where = trillium_mrca,
     position = 0.005,
     edge.length = 0.01
)

tree<-drop.tip(tree,grep("^Sm", tree$tip.label, value = TRUE) )

tips <- tree$tip.label
tips
plot(tree)
nodelabels(cex = 0.6, frame = "none")

library(readr)
data <- read.csv("data.csv", row.names = 1)

analysis_tree <- tree
analysis_tree$tip.label <- gsub(" ", "", analysis_tree$tip.label)
analysis_data <- data
rownames(analysis_data) <- gsub(" ", "", rownames(analysis_data))

obj <- name.check(analysis_tree, analysis_data)
obj

cvalues2 <- setNames((analysis_data$GS), rownames(analysis_data))

fitted <- fastAnc(analysis_tree, log(cvalues2))
cMap <- contMap(analysis_tree, cvalues2, plot = FALSE, method="user", anc.states=exp(fitted), res=1000)
library(viridis)
library(colorspace)
cMap$cols[] <- viridis::viridis(1001, option = "C", begin = 0.05, end = 0.95)
obj <- plotTree.barplot(analysis_tree, cvalues2, args.plotTree=list(fsize=0.7))

## split plotting area
layout(matrix(c(1,2,3),1,3),widths=c(0.5,0.25,0.25))
par(mar=c(4.5,3.8,2.2,1.0), bg = "white") # Adjust margins

plot(cMap$tree,cMap$cols,fsize=0.8,
     mar=c(3.8,1.0,2.0,0.5),tips=obj,
     lwd=2,outline=FALSE,ylim=range(obj),
     ftype="i",)
add.color.bar(0.5,cMap$cols,title="Genome size (Gbp)",lwd=3,fsize=0.8)

colors <- c("#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#ffd92f", "#e5c494", "#b3b3b3")
satellite<-setNames(analysis_data$Satellite, rownames(analysis_data))
plotTree.barplot(analysis_tree,satellite[analysis_tree$tip.label],
                 args.plotTree=list(plot=FALSE),
                 args.barplot=list(xlab="Satellite %", col="#ffd92f"),
                 add=TRUE,ylim=range(obj),cex.lab=0.9,cex.axis=0.9)

# Add another barplot
gypsy<-setNames(analysis_data$Ty3.Gypsy, rownames(analysis_data))
plotTree.barplot(analysis_tree, gypsy[analysis_tree$tip.label],
                 args.plotTree=list(plot=FALSE),
                 args.barplot=list(xlab="Gypsy %", col="#fc8d62"),
                 add=TRUE,ylim=range(obj),cex.lab=0.9,cex.axis=0.9)


#######Reconstructions
layout(matrix(c(1,2,3),1,3),widths=c(2,2,2))
par(mar=c(5.1,4.1,2.1,1.1)) # Adjust margins
cvalues44<-setNames(analysis_data$Satellite, rownames(analysis_data))
cvalues44

fit44<-fastAnc(analysis_tree, cvalues44, vars = TRUE, CI = TRUE)
fit44
write.csv(fit44$ace, file = "Satellite.csv")
analysis_tree<-reorder.phylo(analysis_tree)
obj44<-contMap(analysis_tree, cvalues44, plot = FALSE)
obj44$cols[]<-rev(rainbow(1001, start = 0, end = 0.75))
plot(obj44, type = "phylogram", tip.label = FALSE, res = 1000, lwd = 3, outline = FALSE, legend = 0.4*max(nodeHeights(analysis_tree)),mar=c(0.1,0.1,3.1,0.1))
title(main="Satellite")


cvalues43<-setNames(analysis_data$Ty3.gypsy , rownames(analysis_data))
cvalues43

fit44<-fastAnc(analysis_tree, cvalues43, vars = TRUE, CI = TRUE)
fit44
write.csv(fit44$ace, file = "Gypsy.csv")
analysis_tree<-reorder.phylo(analysis_tree)
obj44<-contMap(analysis_tree, cvalues43, plot = FALSE)
obj44$cols[]<-rev(rainbow(1001, start = 0, end = 0.75))
plot(obj44, type = "phylogram", tip.label = FALSE, res = 1000, lwd = 3, outline = FALSE, legend = 0.4*max(nodeHeights(analysis_tree)),mar=c(0.1,0.1,3.1,0.1))
title(main="Gypsy")


cvalues43<-setNames(analysis_data[["X1Cx"]] , rownames(analysis_data))
cvalues43

fit44<-fastAnc(analysis_tree, cvalues43, vars = TRUE, CI = TRUE)
fit44
write.csv(fit44$ace, file = "1Cx.csv")
gs_nodes <- data.frame(
     node = as.integer(names(fit44$ace)),
     estimate = as.numeric(fit44$ace),
     lower = fit44$CI95[, 1],
     upper = fit44$CI95[, 2]
)
write.csv(gs_nodes, file = "1Cx_node_reconstruction.csv", row.names = FALSE)
analysis_tree<-reorder.phylo(analysis_tree)
obj44<-contMap(analysis_tree, cvalues43, plot = FALSE)
obj44$cols[]<-viridis::viridis(1001, option = "C", begin = 0.05, end = 0.95)
plot(obj44, type = "phylogram", tip.label = FALSE, res = 1000, lwd = 2, outline = FALSE, legend = 0.32*max(nodeHeights(analysis_tree)),mar=c(0.1,0.1,3.1,0.1))
title(main="1Cx")


cvalues43<-setNames(analysis_data$Ty1.copia , rownames(analysis_data))
cvalues43

fit44<-fastAnc(analysis_tree, cvalues43, vars = TRUE, CI = TRUE)
fit44
write.csv(fit44$ace, file = "Copia.csv")
analysis_tree<-reorder.phylo(analysis_tree)
obj44<-contMap(analysis_tree, cvalues43, plot = FALSE)
obj44$cols[]<-rev(rainbow(1001, start = 0, end = 0.75))
plot(obj44, type = "phylogram", tip.label = FALSE, res = 1000, lwd = 3, outline = FALSE, legend = 0.4*max(nodeHeights(analysis_tree)),mar=c(0.1,0.1,3.1,0.1))
title(main="Copia")

analysis_data$single<-100-rowSums(analysis_data[2:11])
cvalues43<-setNames(analysis_data$Single  , rownames(analysis_data))
cvalues43

fit44<-fastAnc(analysis_tree, cvalues43, vars = TRUE, CI = TRUE)
fit44
write.csv(fit44$ace, file = "Single.csv")
analysis_tree<-reorder.phylo(analysis_tree)
obj44<-contMap(analysis_tree, cvalues43, plot = FALSE)
obj44$cols[]<-rev(rainbow(1001, start = 0, end = 0.75))
plot(obj44, type = "phylogram", tip.label = FALSE, res = 1000, lwd = 3, outline = FALSE, legend = 0.4*max(nodeHeights(analysis_tree)),mar=c(0.1,0.1,3.1,0.1))
title(main="Single")
