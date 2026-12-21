
## Run ALDEx2 and return statistics
## The users must install ALDEx2 beforehand
## BiocManager::install("ALDEx2")

library(ALDEx2)

argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) != 9L) {
    stop("ALDEx2 requires an explicit contrast (level1 and level2).")
}

abundance <- argv[1]
meta <- argv[2]
condition <- argv[3]
outPath <- argv[4]
outImagePath <- argv[5]
mcSamples <- as.integer(argv[6])
outputDir <- as.character(argv[7])
level1 <- argv[8]
level2 <- argv[9]

abund <- read.table(abundance, sep="\t", row.names=1, header=1, check.names=FALSE)
meta <- read.table(meta, sep="\t", row.names=1, header=TRUE, check.names=FALSE,
                   colClasses="character", na.strings="", comment.char="", quote='"')
abund_col <- colnames(abund)

abund <- apply(abund, 1, function(x) as.integer(x))
row.names(abund) <- abund_col

inc_samples <- intersect(row.names(meta), colnames(abund))
groups <- meta[inc_samples, condition]
if (level1 == level2 || anyNA(groups) || !setequal(unique(groups), c(level1, level2))) {
    stop("ALDEx2 requires two distinct groups matching the requested contrast.")
}

# ALDEx2 subtracts the first factor level from the second. Encode the
# requested level1 - level2 contrast independently of label and sample order.
conds <- ifelse(groups == level1, "2", "1")
res <- aldex(abund[, inc_samples, drop=FALSE], conds, mcSamples)
x <- as.data.frame(res)
group_cols <- match(c("rab.win.1", "rab.win.2"), names(x))
names(x)[group_cols] <- paste0("rab.win.", c(level2, level1))
write.table(x, file=outPath, sep="\t", quote=FALSE)

## Image
png(outImagePath, width=10, height=5, res=96, units="in")
par(mfrow=c(1,2))
aldex.plot(res, type="MA", test="welch", xlab="Log-ratio abundance",
    ylab="Difference", main='Bland-Altman plot')
aldex.plot(res, type="MW", test="welch", xlab="Dispersion",
    ylab="Difference", main='Effect plot')
dev.off()

sess <- sessionInfo()
save(sess, file=paste0(outputDir, "/session_aldex2.rda"))
