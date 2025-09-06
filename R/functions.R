#' propnorm
#'
#' @param df data frame for analysis
#' @param varfact names of columns for data frame
#' @param ... additional arguments
#'
#' @return
#' @export
#' @importFrom ggplot2 ggplot geom_point stat_smooth ggtitle aes
#' @importFrom dplyr select_if
#'
#' @examples
#' \dontrun{pronorm(df = df, varfact = c('A','B'))}
propnorm <- function(df,varfact,...){
  names(df) <- varfact
  new <- df |>
    select_if(is.numeric)

  n <- (dim(new)[2])
  p1p2 <- matrix(ncol = dim(new)[2],
                 nrow = 2)

  Norm <- matrix(ncol = dim(new)[2],
                 nrow = 3)

  for (i in 1:n){
    temp <- sort(new[,i])
    q <- qnorm((1:length(temp) - 0.5)/length(temp), 0, 1)
    mu <- mean(temp)
    sig <- sd(temp)
    L1 <- mu - sig
    L2 <- mu - 2*sig
    U1 <- mu + sig
    U2 <- mu + 2*sig
    mat <- matrix(nrow = length(temp), ncol = 1)

    for (k in 1:length(temp)){
      mat[k,1] <- ifelse(temp[k] < L2 | temp[k] > U2, 3,
                         ifelse(temp[k] >= L1 & temp[k] <= U1, 1, 2))
    }

    p1p2[1,i] <- length(which(mat[,1] == 1))/length(mat[,1])
    p1p2[2,i] <- length(which(mat[,1] == 1))/length(mat[,1]) + length(which(mat[,1] == 2))/length(mat[,1])
    Norm[1,i] <- ifelse(round(p1p2[1,i], 3) > 0.673 & round(p1p2[1,i], 3) < 0.693, "Norm", "NonNorm")
    Norm[2,i] <- ifelse(round(p1p2[2,i], 3) > 0.944 & round(p1p2[2,i], 3) < 0.964, "Norm", "NonNorm")
    Norm[3,i] <- ifelse(Norm[1,i] == "Norm" & Norm[2,i] == "Norm", "Both", "One or Neither")

    frame <- data.frame(Data = temp,
                        Quantile = q)

    plt <- frame |>
      ggplot(aes(x = Quantile, y = Data)) +
      geom_point(col = 'orange') +
      stat_smooth(method = "lm", formula = y ~ x) +
      ggtitle(paste0("Q-Q Plot: Variable_", i))

    print(plt)
  }

  con <- matrix(nrow = 1, ncol = dim(new)[2])

  for (i in 1: dim(new)[2]){
    con[,i] <- ifelse(Norm[3,i] == "Both", "Norm", "NonNorm")
  }
  list(P1_P2_Matrix = p1p2,
       Norm_Matrix = Norm,
       Conclusion = con)
}


#' statdist
#'
#' @param df matrix for analysis
#'
#' @return
#' @export
#' @importFrom ggplot2 ggplot geom_point stat_smooth ggtitle xlab ylab aes
#'
#' @examples
#' \dontrun{statdist(df = df)}
statdist <- function(df){
  S <- cov(df)
  mu <- colMeans(df)
  mumat <- matrix(mu, ncol = 1)
  distance <- matrix(nrow = length(df[,1]))
  for (i in 1:length(df[,1])){
    distance[i,] <- t(df[i,] - mumat) %*% solve(S) %*% (df[i,] - mumat)
  }

  limit <- qchisq(0.5, df = dim(df)[2])
  c <- sqrt(limit)
  e <- eigen(S)
  vec <- e$vectors
  eig <- sqrt(e$values)
  a <- c * eig[1]
  b <- c * eig[2]
  phi <- atan(vec[,1][2] / vec[,1][1])
  t <- seq(0, 2 * pi, length=(1000))
  x <- mu[1] + a * cos(t) * cos(phi) - b * sin(t) * sin(phi)
  y <- mu[2] + a * cos(t) * sin(phi) + b * sin(t) * cos(phi)
  plot(x,y,type = "l", col='red', xlab = "X1", ylab = "X2", main = "50% Constant Density Contour")
  points(df[,1],df[,2], pch = 16, cex = 0.5, col = 'black')

  q <- qchisq((df[,1] - 0.5)/length(df[,1]), 2)
  qq <- data.frame(y = sort(distance),
                   x = q)
  plt <- qq |>
    ggplot(aes(x = x, y= y)) +
    geom_point() +
    stat_smooth(method = "lm", formula = y ~ x) +
    ggtitle("Theoretical to Tested Quantiles") +
    xlab("Theoretical Quantiles") +
    ylab("Experimental Quantiles")
  print(plt)
  list(distance = distance)
}

#' myboxcox
#'
#' @param df matrix for analysis
#'
#' @return
#' @export
#'
#' @examples
#' \dontrun{myboxcox(df = df)}
myboxcox <- function(df){
  n <- length(df[,1])
  x <- df[,1]
  myfun <- function(lambda){
    ifelse(lambda != 0, -n/2 * log(sum(((x^lambda - 1)/lambda - mean((x^lambda - 1)/lambda))^2)/n) + (lambda - 1) * sum(log(x)),
           -n/2 * log(sum((log(x) - mean(log(x))^2)/n) + (lambda - 1) * sum(log(x))))
  }

  optimize(myfun, interval = c(-2, 2), maximum = TRUE)
}
