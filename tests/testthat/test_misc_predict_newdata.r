### library(metafor); library(testthat); Sys.setenv(NOT_CRAN="true")

context("Checking misc: predict() function with the 'newdata' argument")

source("settings.r")

dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
dat$alloc <- factor(dat$alloc)

cmp <- function(pred1, pred2) {
   nms <- c("pred", "se", "ci.lb", "ci.ub", "pi.lb", "pi.ub")
   expect_equivalent(unclass(pred1)[nms], unclass(pred2)[nms], tolerance=1e-8)
}

test_that("predict() with 'newdata' reproduces the fitted values for rma.uni() models", {

   skip_if_not_installed("splines")

   forms <- list(~ ablat, ~ alloc, ~ ablat * year, ~ ablat + alloc, ~ 0 + ablat + alloc,
                 ~ splines::ns(ablat, df=3), ~ poly(ablat, 2), ~ ablat + I(ablat^2) + scale(year))

   for (f in forms) {
      res <- rma(yi, vi, mods=f, data=dat)
      cmp(predict(res, newdata=dat), predict(res))
      expect_equal(unname(predict(res, newdata=dat)$slab), rownames(dat))
   }

   ### also when the formula is specified via the 'yi' argument

   res <- rma(yi ~ ablat + alloc, vi, data=dat, method="REML", test="knha")
   cmp(predict(res, newdata=dat), predict(res))

})

test_that("predict() with 'newdata' uses the terms of the fitted model for data-dependent bases", {

   skip_if_not_installed("splines")

   nd <- dat[1:3,]

   res <- rma(yi, vi, mods = ~ splines::ns(ablat, df=3), data=dat)
   expect_equivalent(predict(res, newdata=nd)$pred, predict(res)$pred[1:3], tolerance=1e-8)

   # naive approach (basis recomputed on 'newdata') gives different values

   naive <- predict(res, newmods = model.matrix(formula(res), nd)[,-1])
   expect_true(all(abs(naive$pred - predict(res)$pred[1:3]) > 1e-3))

   res <- rma(yi, vi, mods = ~ poly(ablat, 2), data=dat)
   expect_equivalent(predict(res, newdata=nd)$pred, predict(res)$pred[1:3], tolerance=1e-8)
   naive <- predict(res, newmods = model.matrix(formula(res), nd)[,-1])
   expect_true(all(abs(naive$pred - predict(res)$pred[1:3]) > 1e-3))

   res <- rma(yi, vi, mods = ~ scale(ablat), data=dat)
   expect_equivalent(predict(res, newdata=nd)$pred, predict(res)$pred[1:3], tolerance=1e-8)
   naive <- predict(res, newmods = model.matrix(formula(res), nd)[,-1])
   expect_true(all(abs(naive$pred - predict(res)$pred[1:3]) > 1e-3))

})

test_that("predict() with 'newdata' gives the same results as 'newmods' for new values", {

   skip_if_not_installed("splines")

   nd <- data.frame(ablat=c(20, 40, 55), year=c(1950, 1965, 1980), alloc=c("random", "alternate", "systematic"), stringsAsFactors=FALSE)

   res <- rma(yi, vi, mods = ~ ablat + alloc, data=dat)
   X <- cbind(ablat=c(20, 40, 55), allocrandom=c(1, 0, 0), allocsystematic=c(0, 0, 1))
   cmp(predict(res, newdata=nd), predict(res, newmods=X))
   cmp(predict(res, newdata=nd, intercept=FALSE), predict(res, newmods=X, intercept=FALSE))
   cmp(predict(res, newdata=nd[2,]), predict(res, newmods=X[2,]))
   expect_equivalent(predict(res, newdata=nd, transf=exp, addx=TRUE)$X, cbind(1, X))

   res <- rma(yi, vi, mods = ~ ablat * year, data=dat)
   X <- cbind(nd$ablat, nd$year, nd$ablat * nd$year)
   cmp(predict(res, newdata=nd), predict(res, newmods=X))

   res <- rma(yi, vi, mods = ~ 0 + ablat + alloc, data=dat)
   X <- cbind(ablat=nd$ablat, allocalternate=c(0, 1, 0), allocrandom=c(1, 0, 0), allocsystematic=c(0, 0, 1))
   cmp(predict(res, newdata=nd), predict(res, newmods=X))

   ### spline basis built by hand from the fitted basis

   b <- splines::ns(dat$ablat, df=3)
   res <- rma(yi, vi, mods = ~ splines::ns(ablat, df=3), data=dat)
   X <- predict(b, nd$ablat)
   cmp(predict(res, newdata=nd), predict(res, newmods=matrix(X, ncol=3)))

   ### single moderator, single new value, and missing values in 'newdata'

   res <- rma(yi, vi, mods = ~ ablat, data=dat)
   cmp(predict(res, newdata=data.frame(ablat=30)), predict(res, newmods=30))
   sav <- predict(res, newdata=data.frame(ablat=c(10, NA, 30)))
   expect_equivalent(sav$pred, predict(res, newmods=c(10, 30))$pred, tolerance=1e-8)
   expect_equal(length(sav$pred), 2L)

})

test_that("predict() with 'newdata' works for models with 'subset' and missing values", {

   dat2 <- dat
   dat2$ablat[c(2, 7)] <- NA

   res <- suppressWarnings(rma(yi, vi, mods = ~ scale(ablat) + I(ablat^2) + alloc, data=dat2, subset=year > 1950))
   cmp(predict(res, newdata=dat2[dat2$year > 1950,]), predict(res))
   expect_equivalent(predict(res, newdata=dat2[dat2$year > 1950,][1:4,])$pred, predict(res)$pred[1:4], tolerance=1e-8)

})

test_that("predict() with 'newdata' works for rma.mv() models", {

   res <- rma.mv(yi, vi, mods = ~ ablat + alloc, random = ~ 1 | trial, data=dat)
   cmp(predict(res, newdata=dat), predict(res))

   nd <- data.frame(ablat=c(20, 40), alloc=c("random", "systematic"))
   X <- cbind(ablat=c(20, 40), allocrandom=c(1, 0), allocsystematic=c(0, 1))
   cmp(predict(res, newdata=nd), predict(res, newmods=X))

})

test_that("predict() with 'newdata' works for location-scale models", {

   res <- rma(yi, vi, mods = ~ ablat + alloc, scale = ~ ablat, data=dat)
   cmp(predict(res, newdata=dat), predict(res))

   nd <- data.frame(ablat=c(20, 40), alloc=c("random", "systematic"))
   X <- cbind(ablat=c(20, 40), allocrandom=c(1, 0), allocsystematic=c(0, 1))
   cmp(predict(res, newdata=nd), predict(res, newmods=X, newscale=cbind(c(20, 40))))

   res <- rma(yi, vi, mods = ~ ablat, scale = ~ 1, data=dat)
   cmp(predict(res, newdata=dat), predict(res, newmods=cbind(dat$ablat), newscale=1))

   res <- rma(yi, vi, scale = ~ ablat, data=dat)
   cmp(predict(res, newdata=dat), predict(res, newmods=1, newscale=cbind(dat$ablat)))

})

test_that("predict() gives errors for invalid use of 'newdata'", {

   res <- rma(yi, vi, mods = ~ ablat + alloc, data=dat)

   expect_error(predict(res, newdata=data.frame(ablat=30, alloc="other")))
   expect_error(predict(res, newdata=data.frame(ablat=30)))
   expect_error(predict(res, newdata=c(ablat=30, alloc=1)))
   expect_error(predict(res, newdata=dat, newmods=c(30, 0, 0)))
   expect_error(predict(rma(yi, vi, data=dat), newdata=dat))

   ### model fitted with a matrix

   res <- rma(yi, vi, mods = cbind(ablat, year), data=dat)
   expect_error(predict(res, newdata=dat), "newmods")
   res <- rma(dat$yi, dat$vi, mods = model.matrix(~ ablat + alloc, dat)[,-1])
   expect_error(predict(res, newdata=dat), "newmods")

   ### model fitted without 'data'

   res <- rma(dat$yi, dat$vi, mods = ~ dat$ablat)
   expect_error(predict(res, newdata=dat), "newmods")
   res <- rma(dat$yi, dat$vi, mods = ~ ablat, data=dat)
   expect_equivalent(predict(res, newdata=dat)$pred, predict(res)$pred)

   ### data stored in the model object does not reproduce the model matrix

   res <- rma(yi, vi, mods = ~ ablat, data=dat)
   res$data$ablat <- res$data$ablat + 1
   expect_error(predict(res, newdata=dat), "reconstructed")

   ### location-scale model

   res <- rma(yi, vi, mods = ~ ablat, scale = ~ ablat, data=dat)
   expect_error(predict(res, newdata=dat, newmods=30))
   expect_error(predict(res, newdata=dat, newscale=30))

   ### newmods must keep working

   res <- rma(yi, vi, mods = ~ ablat + alloc, data=dat)
   expect_equivalent(predict(res, newmods=c(30, 1, 0))$pred, predict(res, newdata=data.frame(ablat=30, alloc="random"))$pred, tolerance=1e-8)

})
