### BART (BART package, wbart) for centered data ###
# args: f c [outcome]   (fold, seed, outcome math or read; default read)
{
  library(BART)
  library(tidyverse)
  load("scale_input.RData")
}

arguments = commandArgs(trailingOnly=TRUE)
f = as.numeric(arguments[[1]])
c = as.numeric(arguments[[2]])
o = ifelse(length(arguments) >= 3, arguments[[3]], "read")

### Run ###
set.seed(c)
df <- if (o == "math") dfm else dfr

train_index <- train_index[[f]]
test_index <- test_index[[f]]

Y_train <- df$y[train_index]
Y_test <- df$y[test_index]

X_cont <- df %>%
  dplyr::select(time, numsib, income) %>% as.matrix()

X_cat <- df %>% 
  dplyr::select(momed, daded, gender, help, famstr, region, urban, 
                amerin, asian, pacisl, black, white, hisp, mt1rac) %>% 
  mutate_if(is.character, as.factor) %>% 
  mutate_if(is.factor, as.numeric) %>%
  mutate(across(gender:mt1rac, function(a){a=a-1})) %>% 
  as.matrix()

X_all <- cbind(X_cat, X_cont)

X_train <- X_all[train_index,]
X_test <- X_all[test_index,]

ndpost <- 1000
nskip <- 1000

fit <- wbart(x.train = X_train,
             y.train = Y_train,
             x.test = X_test, sparse = T,
             ndpost = ndpost, nskip = nskip)

# posterior predictive draws: mean draws plus residual noise, per observation
sig <- tail(fit$sigma, ndpost)
ystar_train <- fit$yhat.train + sig * matrix(rnorm(length(fit$yhat.train)), nrow = ndpost)
ystar_test <- fit$yhat.test + sig * matrix(rnorm(length(fit$yhat.test)), nrow = ndpost)

# evaluation
# rmse
in_rmse <- sqrt(mean( (Y_train - fit$yhat.train.mean)^2 ))
out_rmse <- sqrt(mean( (Y_test - fit$yhat.test.mean)^2 ))

# smse
in_smse <-  mean((Y_train - fit$yhat.train.mean)^2)/mean((Y_train - mean(Y_train))^2)
out_smse <- mean((Y_test - fit$yhat.test.mean)^2)/mean((Y_test - mean(Y_train))^2)

# prediction interval coverage, per observation
in_l <- apply(ystar_train, 2, quantile, probs = .025)
in_u <- apply(ystar_train, 2, quantile, probs = .975)
out_l <- apply(ystar_test, 2, quantile, probs = .025)
out_u <- apply(ystar_test, 2, quantile, probs = .975)

in_coverage <- mean(Y_train >= in_l & Y_train <= in_u)
out_coverage <- mean(Y_test >= out_l & Y_test <= out_u)

# time
out_time <- fit$proc.time["elapsed"]

# Save all the outputs
out <- data.frame(in_rmse = in_rmse, out_rmse = out_rmse, 
                  in_smse = in_smse, out_smse = out_smse,
                  in_coverage = in_coverage, out_coverage = out_coverage, time = out_time)
rownames(out) <- "BART"

assign(paste0(o, "_fold_", f, "_BART"), out)

save(list = paste0(o, "_fold_", f, "_BART"), file = paste0(o, "_fold_", f, "_all_BART.RData"))
