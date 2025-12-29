# Create the dataset in R
algae <- data.frame(
  Species = c("Scenedesmus","Pediastrum","Oedogonium","Spirogyra","Bulbochaete",
              "Closterium","Chlorella","Pleurotaenium","Triplocera","Xanthidium",
              "Cosmarium","Staurastrum","Gonatozygon","Mesotaenium","Euastrum",
              "Geminella","Netrium","Chlorogloea","Merismopedia","Chlosteriopsis",
              "Ulothrix","Desmidium","Penium","Euglena","Micrasteria","Microspora",
              "Ankistrodesmus","Zygnema","Chlamydomonus"),
  June = c(1.55,0.44,3.38,0,0,2.47,0,1.74,1.17,0,3.17,2.27,1.12,0.33,0.93,0.31,0.68,0,0,1.47,0,0.04,-0.29,0.33,0,0,0,0,0),
  July = c(1.14,0.24,3.39,2.19,	2.27,	2.31,	0.55,	1.4,	0.82,	-1.45,	2.99,	2.23,	1.03,	-0.13,	1.25,	0.27,	0.17,	-1.38,	0.02,	1.26,-0.41,0.01,-0.62,0.22,	0.53,	0,0,0,0),
  Aug  = c(2.1,1.01,3.21,2.17,2.36,2.25,0.62,1.86,0.97,0,3,1.84,0,0,0.96,0.75,1.31,0,0,1.5,-2.14,-1.22,0,0,0,-1.57,-1.04,-0.15,-3.93),
  Sep  = c(2.25,1.4,3.24,2.41,1.94,1.82,0.3,1.39,0,0,2.39,0,0,0,0.8,0,0,0,0,2.19,0,0,0,0,0,0,1.4,-0.39,0)
)
algae_data <- algae[ , 2:5]
#rownames(algae_data) <- algae$Species
# Check structure
str(algae)
#Mean abundance per species across months
plot(rowMeans(algae[ , 2:5]))

# Average abundance per month
plot(colMeans(algae[ , 2:5]),type="l",col="forestgreen")

d<-dist(algae_data, method="minkowski")
fit <- isoMDS(d, k=2) # k is the number of dim
fit
x <- fit$points[,1]
y <- fit$points[,2]
plot(x, y, xlab="Coordinate 1", ylab="Coordinate 2",
     main="Nonmetric MDS", type="n")
abline(h=0)
abline(v=0)
text(x, y, labels = row.names(algae_data), cex=.6,col="blue")
#Bray Curtis process
algae_data <- algae[ , 2:5]
rownames(algae_data) <- algae$Species
algae_nmds <- metaMDS(algae_data, distance = "bray", k =2, trymax = 50)
plot(algae_nmds, type = "t")
abline(v=0)
abline(h=0)
stressplot(algae_nmds)
fit2 <- envfit(algae_nmds, algae_data, permutations = 999)

plot(fit2, p.max = 0.005)  # show significant species



#temporal turnover: how species composition changes over time
algae_time <- t(algae_data)

# Calculate Bray-Curtis dissimilarity between months
bc_dist <- vegdist(algae_time, method = "bray")
bc_dist<-as.matrix(bc_dist)
# View dissimilarity matrix
#Extract consecutive dissimilarities
turnover <- c(
  bc_dist["June","July"],
  bc_dist["July","Aug"],
  bc_dist["Aug","Sep"]
)

# Plot temporal turnover
plot(turnover, type="b", xaxt="n", xlab="Month Interval", ylab="Bray-Curtis Dissimilarity")
axis(1, at=1:3, labels=c("June–July","July–Aug","Aug–Sep"))

