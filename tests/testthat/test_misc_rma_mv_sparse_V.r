### library(metafor); library(testthat); Sys.setenv(NOT_CRAN="true"); Sys.setenv(RUN_VIS_TESTS="true")

context("Checking misc: checks of a sparse 'V' matrix in rma.mv()")

source("settings.r")

### helper functions to construct var-cov matrices with a block structure

.blk <- function(s, r) {
   R <- matrix(r, nrow=length(s), ncol=length(s))
   diag(R) <- 1
   return(outer(s, s) * R)
}

.mkV <- function(blocks, perm=NULL) {
   V <- as.matrix(bdiag(blocks))
   if (!is.null(perm))
      V <- V[perm,perm]
   return(V)
}

.classes <- function(V) {
   S <- Matrix(V, sparse=TRUE)
   G <- as(as(S, "generalMatrix"), "CsparseMatrix")
   list(sym=S, gen=G, trip=as(G, "TsparseMatrix"))
}

blocks <- list(.blk(c(.3,.4,.5), .6), .blk(.2, 0), .blk(c(.1,.7), -.2), .blk(c(.5,.5,.2,.3), .8), .blk(.6, 0))
perm   <- c(7, 1, 11, 4, 9, 2, 5, 8, 3, 6, 10)

test_that("sparse positive definiteness check agrees with the dense check.", {

   ### positive definite (contiguous and interleaved blocks)
   V1 <- .mkV(blocks)
   V2 <- .mkV(blocks, perm)

   ### indefinite block (correlation > 1) among positive definite blocks
   b3 <- blocks
   b3[[4]][1,2] <- b3[[4]][2,1] <- 1.5 * sqrt(b3[[4]][1,1] * b3[[4]][2,2])
   V3 <- .mkV(b3, perm)

   ### negative and zero sampling variance in a single-element block
   b4 <- blocks
   b4[[2]][1,1] <- -0.2
   V4 <- .mkV(b4, perm)
   b5 <- blocks
   b5[[5]][1,1] <- 0
   V5 <- .mkV(b5, perm)

   ### zero row and column within a multi-element block
   ### note: V5 and V6 are exactly singular; for such matrices, the dense check can go either way
   ### depending on rounding error (and the order of the rows), so these are compared to FALSE below
   b6 <- blocks
   b6[[1]][2,] <- 0
   b6[[1]][,2] <- 0
   V6 <- .mkV(b6, perm)

   ### one connected (tridiagonal) block and the same with an indefinite element
   V7 <- toeplitz(c(1, .5, rep(0, 98)))
   V8 <- V7
   V8[50,51] <- V8[51,50] <- 2

   ### borderline cases: smallest eigenvalue just above and just below the tolerance
   V9  <- .mkV(list(.blk(1, 0), matrix(c(1,1,1,1+1e-12),2), .blk(1, 0)), c(2,1,4,3))
   V10 <- .mkV(list(.blk(1, 0), matrix(c(1e-16,0,0,1),2), .blk(1, 0)), c(2,1,4,3))

   for (V in list(V1, V2, V3, V4, V7, V8, V9, V10)) {
      for (S in .classes(V)) {
         expect_identical(metafor:::.chkpd.sparse(S), metafor:::.chkpd(V))
      }
   }

   expect_true(metafor:::.chkpd.sparse(Matrix(V2, sparse=TRUE)))
   expect_false(metafor:::.chkpd.sparse(Matrix(V3, sparse=TRUE)))
   expect_false(metafor:::.chkpd.sparse(Matrix(V4, sparse=TRUE)))
   for (S in c(.classes(V5), .classes(V6)))
      expect_false(metafor:::.chkpd.sparse(S))
   expect_false(metafor:::.chkpd(.mkV(b5)))
   expect_false(metafor:::.chkpd(.mkV(b6)))
   expect_false(metafor:::.chkpd.sparse(Matrix(V8, sparse=TRUE)))
   expect_true(metafor:::.chkpd.sparse(Matrix(V9, sparse=TRUE)))
   expect_false(metafor:::.chkpd.sparse(Matrix(V10, sparse=TRUE)))

   ### diagonal matrices
   expect_true(metafor:::.chkpd.sparse(Diagonal(5)))
   expect_true(metafor:::.chkpd.sparse(Diagonal(5, 1:5)))
   expect_false(metafor:::.chkpd.sparse(Diagonal(5, c(1,2,0,4,5))))

   ### non-finite values give the same error as for the dense check
   V11 <- V2
   V11[2,2] <- Inf
   V12 <- V2
   V12[1,11] <- V12[11,1] <- Inf
   for (V in list(V11, V12)) {
      expect_error(metafor:::.chkpd.sparse(Matrix(V, sparse=TRUE)), "infinite or missing values in 'x'", fixed=TRUE)
      expect_error(metafor:::.chkpd(V), "infinite or missing values in 'x'", fixed=TRUE)
   }

})

test_that("blocks of a sparse matrix are correctly identified.", {

   S <- Matrix(.mkV(blocks, perm), sparse=TRUE)
   trip <- metafor:::.sparsetrip(S)
   lab <- metafor:::.sparseblocks(trip$i, trip$j, nrow(S))
   expect_equivalent(lab, c(1,2,3,4,1,2,7,1,2,7,1))

   ### chain whose rows are numbered so that the block has to be linked up in several steps
   k <- 200
   p <- order((seq_len(k) * 37) %% k)
   A <- toeplitz(c(1, .3, rep(0, k-2)))[p,p]
   trip <- metafor:::.sparsetrip(Matrix(A, sparse=TRUE))
   expect_true(all(metafor:::.sparseblocks(trip$i, trip$j, k) == 1))

})

test_that("checksum of a sparse 'V' matrix is identical to the checksum of the dense matrix.", {

   V <- .mkV(blocks, perm)
   for (S in .classes(V)) {
      expect_identical(metafor:::.digestV(S), digest::digest(as.matrix(S)))
      expect_identical(metafor:::.digestV(S), digest::digest(V))
   }

   ### connected matrix, diagonal matrices, and matrices with explicitly stored zeros (also -0) and NA
   V7 <- toeplitz(c(1, .5, rep(0, 98)))
   S1 <- sparseMatrix(i=c(1,2,3,1,3), j=c(1,2,3,2,1), x=c(1,-0,NA,0,2), dims=c(3,3))
   for (S in list(Matrix(V7, sparse=TRUE), Diagonal(4), Diagonal(4, c(.1,0,.3,.4)), S1)) {
      expect_identical(metafor:::.digestV(S), digest::digest(as.matrix(S)))
   }

   ### also when digest() uses serialization version 3
   op <- options(serializeVersion=3)
   on.exit(options(op))
   S <- Matrix(V, sparse=TRUE)
   expect_identical(metafor:::.digestV(S), digest::digest(as.matrix(S)))
   options(op)

   ### dense matrices are handled as before
   expect_identical(metafor:::.digestV(V), digest::digest(V))

})

test_that("rma.mv() gives the same checksums and warnings for a sparse 'V' matrix as before.", {

   dat <- dat.assink2016
   V <- vcalc(vi, cluster=study, obs=esid, rho=0.6, data=dat)
   res1 <- rma.mv(yi, V, random = ~ 1 | study/esid, data=dat, sparse=TRUE)
   res2 <- rma.mv(yi, V, random = ~ 1 | study, data=dat, sparse=TRUE)

   expect_identical(res1$chksumV, digest::digest(as.matrix(res1$V)))

   ### model comparison works as before
   sav <- anova(res1, res2)
   expect_equivalent(sav$LRT, 379.0295, tolerance=.tol[["test"]])

   ### interleaved rows (studies not in contiguous blocks)
   dat <- dat[order(dat$esid, dat$study),]
   V <- vcalc(vi, cluster=study, obs=esid, rho=0.6, data=dat)
   res3 <- rma.mv(yi, V, random = ~ 1 | study/esid, data=dat, sparse=TRUE)
   expect_identical(res3$chksumV, digest::digest(as.matrix(res3$V)))
   expect_equivalent(coef(res3), coef(res1), tolerance=.tol[["coef"]])

   ### warning for a 'V' matrix that is not positive definite
   V[1,2] <- V[2,1] <- 2 * sqrt(V[1,1] * V[2,2])
   expect_warning(rma.mv(yi, V, random = ~ 1 | study/esid, data=dat, sparse=TRUE), "not positive definite")
   expect_warning(rma.mv(yi, V, random = ~ 1 | study/esid, data=dat, sparse=FALSE), "not positive definite")

})

test_that("checksums of sparse 'V' matrices match those computed by metafor 5.3-6.", {

   skip_on_cran()

   ### values computed with metafor 5.3-6, where chksumV was digest::digest(as.matrix(V))

   dat <- dat.assink2016
   V <- vcalc(vi, cluster=study, obs=esid, rho=0.6, data=dat)
   res <- rma.mv(yi, V, random = ~ 1 | study/esid, data=dat, sparse=TRUE)
   expect_identical(res$chksumV, "eb970ec263c840a20131d48799507932")

   dat <- dat[order(dat$esid, dat$study),]
   V <- vcalc(vi, cluster=study, obs=esid, rho=0.6, data=dat)
   res <- rma.mv(yi, V, random = ~ 1 | study/esid, data=dat, sparse=TRUE)
   expect_identical(res$chksumV, "bc9604dd57d869e3cea0d5d34839a29a")

   dat <- dat.berkey1998
   V <- vcalc(vi=1, cluster=author, rvars=c(v1i, v2i), data=dat)
   res <- rma.mv(yi, V, mods = ~ outcome - 1, random = ~ outcome | trial, struct="UN", data=dat, sparse=TRUE)
   expect_identical(res$chksumV, "7206ccb2b086339b5f2c58f142e80285")

})
