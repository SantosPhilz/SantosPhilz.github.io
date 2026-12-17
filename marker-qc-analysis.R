source("marker-qc-functions.R")
set.seed(547)
n <- 180L; m <- 420L
baseline <- runif(m,.15,.65)
shift <- rnorm(m,0,.10)
group <- rep(c(-1,0,1),each=n/3)
p <- outer(group,shift) + matrix(rep(baseline,each=n),n)
p <- pmin(pmax(p,.03),.97)
g <- matrix(rbinom(n*m,2,p),n)
missing <- runif(m,.005,.15)
g[matrix(runif(n*m),n)<matrix(rep(missing,each=n),n)] <- NA_integer_
tbl <- marker_qc(g)
out <- Sys.getenv("QC_OUTPUT","outputs")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
write.csv(tbl,file.path(out,"qc_thresholds.csv"),row.names=FALSE)
x <- seq(130,490,length.out=nrow(tbl))
y <- 245-172*tbl$markers/m
points <- paste(sprintf("%.1f,%.1f",x,y),collapse=" ")
labs <- sprintf('<text x="%g" y="270" text-anchor="middle">%g%%</text><circle cx="%g" cy="%g" r="6" fill="#176a61"/><text x="%g" y="%g" text-anchor="middle">%d</text>',x,100*tbl$threshold,x,y,x,y-13,tbl$markers)
writeLines(c('<svg xmlns="http://www.w3.org/2000/svg" width="620" height="307" role="img" aria-labelledby="title description"><title id="title">Marker retention by call-rate threshold</title><desc id="description">Number of variable markers retained as the minimum call rate increases. The corresponding CSV also reports PCA sensitivity.</desc><rect width="620" height="307" fill="white"/><g font-family="sans-serif" fill="#192d3c"><text x="50" y="29" font-size="21">Marker retention under stricter call rates</text><text x="50" y="53" font-size="14">Simulated livestock marker counts · 420 starting markers</text><path d="M75 66 V245 H550" fill="none" stroke="#78868c"/>',
             sprintf('<polyline points="%s" stroke="#176a61" stroke-width="3" fill="none"/>',points),labs,
             '<text x="300" y="294" text-anchor="middle">Minimum marker call rate</text></g></svg>'),file.path(out,"retention.svg"))
writeLines(c("# Marker quality control and PCA sensitivity","", 
"Methods demonstration on simulated livestock marker counts. No observed genomic data or DNA sequences are included.","",
sprintf("Raising the call-rate threshold from %.0f%% to %.0f%% retained %d versus %d variable markers. The strictest 2D PCA distances had Spearman correlation %.2f with the least restrictive run.",
100*tbl$threshold[1],100*tail(tbl$threshold,1),tbl$markers[1],tail(tbl$markers,1),tail(tbl$pca_distance_rho,1)),
"", "![Marker retention by call-rate threshold](retention.svg)","",
"Call rate is the observed fraction per marker. Filter variable markers, impute remaining missing calls with marker means, and center and scale retained columns before PCA. Compare pairwise distances to avoid arbitrary PC sign or rotation effects.",
"The result illustrates sensitivity, not a recommended cutoff or evidence of population structure in real animals. Simulated loci are independent; real evaluations should assess marker linkage, batch-linked missingness, sample call rates and imputation choices."),
file.path(out,"report.md"))
