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

   ### zero row and column within a multi-element block and a rank-deficient block (exactly singular,
   ### so the dense check can go either way depending on rounding error and the order of the rows)
   b6 <- blocks
   b6[[1]][2,] <- 0
   b6[[1]][,2] <- 0
   V6 <- .mkV(b6, perm)
   b7 <- blocks
   b7[[4]] <- tcrossprod(sqrt(diag(b7[[4]])))
   V7 <- .mkV(b7, perm)

   ### one connected (tridiagonal) block and the same with an indefinite element
   V8 <- toeplitz(c(1, .5, rep(0, 98)))
   V9 <- V8
   V9[50,51] <- V9[51,50] <- 2

   ### smallest eigenvalue clearly above, close to, and below the tolerance
   eps <- .Machine$double.eps
   V10 <- .mkV(list(.blk(1, 0), matrix(c(1,1,1,1+1e-12),2), .blk(1, 0)), c(2,1,4,3))
   V11 <- .mkV(list(.blk(1, 0), matrix(c(1e-16,0,0,1),2), .blk(1, 0)), c(2,1,4,3))
   V12 <- diag(c(1, eps * (1 + 1e-6), 2))
   V13 <- diag(c(1, eps, 2))
   V14 <- .mkV(list(.blk(1, 0), matrix(c(1,1,1,1+4*eps),2), .blk(1, 0)), c(2,1,4,3))

   ### very small and very large scale
   V15 <- V2 * 1e-10
   V16 <- V2 * 1e12
   V20 <- V2 * 1e-15

   ### all of these must give the same result as the original dense check (for both orderings of the rows)
   for (V in list(V1, V2, V3, V4, V5, V6, V7, V8, V9, V10, V11, V12, V13, V14, V15, V16, V20, .mkV(b5), .mkV(b6), .mkV(b7))) {
      for (S in .classes(V)) {
         expect_identical(metafor:::.chkpd.sparse(S), metafor:::.chkpd(V))
      }
   }

   expect_true(metafor:::.chkpd.sparse(Matrix(V2, sparse=TRUE)))
   expect_false(metafor:::.chkpd.sparse(Matrix(V3, sparse=TRUE)))
   expect_false(metafor:::.chkpd.sparse(Matrix(V4, sparse=TRUE)))
   expect_false(metafor:::.chkpd.sparse(Matrix(V9, sparse=TRUE)))
   expect_false(metafor:::.chkpd.sparse(Matrix(V11, sparse=TRUE)))
   expect_false(metafor:::.chkpd.sparse(Matrix(V13, sparse=TRUE)))

   ### clearly positive definite matrices are certified without the dense check
   cert <- function(S) isTRUE(tryCatch(metafor:::.chkpd.sparse.cert(S, tol=eps), error=function(e) FALSE, warning=function(w) FALSE))
   for (V in list(V1, V2, V8, V15, V16))
      for (S in .classes(V))
         expect_true(cert(S))
   expect_true(cert(Diagonal(5)))
   expect_true(cert(Diagonal(5, 1:5)))
   expect_true(cert(bandSparse(5000, 5000, 0:1, list(rep(1,5000), rep(.4,4999)), symmetric=TRUE)))

   ### but not matrices that are not positive definite or whose smallest eigenvalue is close to the tolerance
   for (V in list(V3, V4, V5, V6, V7, V9, V11, V12, V13, V14, V20))
      for (S in .classes(V))
         expect_false(cert(S))

   ### diagonal matrices
   expect_true(metafor:::.chkpd.sparse(Diagonal(5)))
   expect_true(metafor:::.chkpd.sparse(Diagonal(5, 1:5)))
   expect_false(metafor:::.chkpd.sparse(Diagonal(5, c(1,2,0,4,5))))

   ### non-finite values give the same error as for the dense check
   V17 <- V2
   V17[2,2] <- Inf
   V18 <- V2
   V18[1,11] <- V18[11,1] <- Inf
   for (V in list(V17, V18)) {
      expect_error(metafor:::.chkpd.sparse(Matrix(V, sparse=TRUE)), "infinite or missing values in 'x'", fixed=TRUE)
      expect_error(metafor:::.chkpd(V), "infinite or missing values in 'x'", fixed=TRUE)
   }

   ### only the lower triangular part is used (as for the dense check)
   V19 <- V2
   V19[upper.tri(V19)] <- V19[upper.tri(V19)] * (1 + 1e-10)
   expect_identical(metafor:::.chkpd.sparse(as(as(Matrix(V19, sparse=TRUE), "generalMatrix"), "CsparseMatrix")), metafor:::.chkpd(V19))

})

test_that("checksum of a sparse 'V' matrix is identical to the checksum of the dense matrix.", {

   ### small matrices (with mink=1 to force the use of the sparse code)
   V <- .mkV(blocks, perm)
   for (S in .classes(V)) {
      expect_identical(metafor:::.digestV(S, mink=1L), digest::digest(as.matrix(S)))
      expect_identical(metafor:::.digestV(S, mink=1L), digest::digest(V))
      expect_identical(metafor:::.digestV(S), digest::digest(V))
   }

   ### large matrices (interleaved blocks, connected, and diagonal)
   set.seed(1234)
   k <- 600
   V <- .mkV(lapply(rep(1:5, length.out=150), function(m) .blk(runif(m), .4)))
   p <- sample(nrow(V))
   V <- V[p,p]
   for (S in c(.classes(V), list(Matrix(toeplitz(c(1, .5, rep(0, k-2))), sparse=TRUE), Diagonal(k), Diagonal(k, runif(k))))) {
      expect_false(is.null(metafor:::.digestV.sparse(S, nrow(S))))
      expect_identical(metafor:::.digestV(S), digest::digest(as.matrix(S)))
   }
   expect_identical(metafor:::.digestV(Matrix(V, sparse=TRUE)), digest::digest(V))

   ### unusual storage: triangular, row-compressed, dimnames, explicitly stored zeros (also -0), NA, NaN, Inf,
   ### duplicated elements in triplet format, logical and pattern matrices, and matrices without stored elements
   S1 <- sparseMatrix(i=c(1,2,3,1,3), j=c(1,2,3,2,1), x=c(1,-0,NA,0,2), dims=c(3,3))
   S2 <- sparseMatrix(i=c(1,2,3,1), j=c(1,2,3,3), x=c(NaN,Inf,-Inf,0), dims=c(3,3))
   S3 <- sparseMatrix(i=c(1,2,1), j=c(1,2,2), x=c(1,2,0), dims=c(2,2), symmetric=TRUE)
   S4 <- new("dgTMatrix", i=c(0L,0L,1L,1L), j=c(0L,0L,1L,0L), x=c(.1,.2,.3,.4), Dim=c(2L,2L))
   S5 <- triu(Matrix(matrix(1:16/7, 4), sparse=TRUE))
   S6 <- as(as(Matrix(V, sparse=TRUE), "generalMatrix"), "RsparseMatrix")
   S7 <- Matrix(matrix(c(2,1,1,2), 2, dimnames=list(c("a","b"), c("a","b"))), sparse=TRUE)
   S8 <- sparseMatrix(i=integer(0), j=integer(0), x=numeric(0), dims=c(4,4), symmetric=TRUE)
   S9 <- as(Diagonal(5) > 0, "CsparseMatrix")
   S10 <- as(S9, "nMatrix")
   for (S in list(S1, S2, S3, S4, S5, S6, S7, S8, S9, S10, Diagonal(4), Diagonal(4, c(.1,0,.3,.4)))) {
      expect_identical(metafor:::.digestV(S, mink=1L), digest::digest(as.matrix(S)))
   }

   ### also when digest() uses serialization version 3
   op <- options(serializeVersion=3)
   on.exit(options(op))
   S <- Matrix(V, sparse=TRUE)
   expect_identical(metafor:::.digestV(S), digest::digest(as.matrix(S)))
   expect_identical(metafor:::.digestV(S3, mink=1L), digest::digest(as.matrix(S3)))
   options(op)

   ### matrices that are not sufficiently sparse are handled as before
   S <- Matrix(toeplitz(.9^(0:(k-1))), sparse=TRUE)
   expect_null(metafor:::.digestV.sparse(S, k))
   expect_identical(metafor:::.digestV(S), digest::digest(as.matrix(S)))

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

   ### exactly singular blocks (correlation of 1 within studies): whether the warning is issued must be
   ### decided as by the original (dense) check
   Vs <- suppressWarnings(vcalc(vi, cluster=study, obs=esid, rho=1, data=dat))
   warns <- function(sparse) {
      w <- NULL
      withCallingHandlers(try(rma.mv(yi, Vs, random = ~ 1 | study/esid, data=dat, sparse=sparse), silent=TRUE),
                          warning=function(w.cur) { w <<- c(w, conditionMessage(w.cur)); invokeRestart("muffleWarning") })
      any(grepl("not positive definite", w))
   }
   expect_identical(warns(TRUE), !metafor:::.chkpd(as.matrix(Vs)))
   expect_identical(warns(TRUE), warns(FALSE))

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
