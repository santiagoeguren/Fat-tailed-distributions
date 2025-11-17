#-------------------------------------------------------------------------------
#library
#-------------------------------------------------------------------------------
#Moments
library(moments)
#RQMC
library(qrng) 
#Owen
library(spacefillr) 
# para mvrnorm()
library(MASS)  
#para K3Z
library(expm)



#-------------------------------------------------------------------------------
#functions
#-------------------------------------------------------------------------------



#-------------------------------------------------------------------------------
#Inverse burr
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
#random inverse burr 




rinvburr <- function(n, c, k){
  
  u<-runif(n)
  
  w<-((u)^(-1/k) - 1)^(-1/c)
  
  return(w)
  
}     








#-------------------------------------------------------------------------------
#densidad inverse burr



dinvburr<-function(x, c, k) {
  
  d <- c * k * x^(-c - 1) / (1 + x^(-c))^(k + 1)
  
  d[x <= 0] <- 0
  
  return(d)
}




#-------------------------------------------------------------------------------
#Expectacion  inverse burr 

EW <- function(c,k) {
  
  ew<-k*gamma(k+1/c)*gamma(1-1/c)/gamma(k+1)
  
  return(ew)
  
}




#-------------------------------------------------------------------------------
#VAR  inverse burr 

VarW <- function(c,k) {
  
  
  EW1<-k*gamma(k+1/c)*gamma(1-1/c)/gamma(k+1)
  
  
  
  EW2<-k*gamma(k+2/c)*gamma(1-2/c)/gamma(k+1)
  
  
  varw<-EW2-EW1**2
  
  return(varw)
  
}


#-------------------------------------------------------------------------------
#momentos no centrados de orden r  inverse burr 


EWr <- function(r,c,k){
  
  ewr<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
  
  return(ewr)
  
}

#-------------------------------------------------------------------------------
#k1w


k1w<-function(c,k){

    mu_prima_1<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)

    return(mu_prima_1)

}



#-------------------------------------------------------------------------------
#k2w


k2w<-function(c,k){
  
  r<-1
  
  mu_prima_1<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
  
  k1<-mu_prima_1
  
  
  r<-2
  
  mu_prima_2<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
  
  k2<-mu_prima_2-mu_prima_1**2
  
   return(k2)
   
  
}


#-------------------------------------------------------------------------------
#k3w


k3w<-function(c,k){
  
  r<-1
  
  mu_prima_1<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
  
  k1<-mu_prima_1
  
  
  r<-2
  
  mu_prima_2<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
  
  k2<-mu_prima_2-mu_prima_1**2
  
  
  r<-3
  
  mu_prima_3<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
  
  k3<-mu_prima_3-3*mu_prima_1*mu_prima_2+2*mu_prima_1^3
  
  
  return(k3)
 
  
  
}





#-------------------------------------------------------------------------------
#mean-varianza normal inverse burr
#-------------------------------------------------------------------------------



#-------------------------------------------------------------------------------
#expectation mean-varianza normal inverse burr


emvnmib <- function(er,lambda,EW){
  
  mu<-er+EW*lambda
  
  return(mu)
  
}





#-------------------------------------------------------------------------------
#var mean-varianza normal inverse burr


varmvnmib<- function(EW,omega,VarW,lambda){
  
  varx<-EW*omega+VarW(c,k)*(lambda%*%t(lambda))
  
  return(varx)
  
}


#-------------------------------------------------------------------------------
#Cumulant 3 order


K3X=function(er, lambda, omega, c, k){
  
  r<-1
  
  mu_prima_1<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
  
  k1<-mu_prima_1
  
  
  r<-2
  
  mu_prima_2<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
  
  k2<-mu_prima_2-mu_prima_1**2
  
  
  r<-3
  
  mu_prima_3<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
  
  k3<-mu_prima_3-3*mu_prima_1*mu_prima_2+2*mu_prima_1^3
  
  
  k3x<-as.matrix(kronecker(k3*(lambda %*%t(lambda)),lambda))+
    
  as.matrix(kronecker(k2*lambda,omega))+
    
  as.matrix((k2*as.vector(omega))%*%t(lambda))+
    
  as.matrix(kronecker(k2*omega,lambda))
 
  
  return(k3x)
  
  
  
}


#-------------------------------------------------------------------------------
#Cumulant 3 order empirico

K3Xemp <- function(X) {
  
  # X: matriz de datos (n x d)
  
  n <- nrow(X)
  
  d <- ncol(X)
  
  # Centrar datos
  mu <- colMeans(X)
  
  Xc <- scale(X, center = TRUE, scale = FALSE)
  
  # Inicializar tensor K3 (d x d x d)
  
  K3_tensor <- array(0, dim = c(d, d, d))
  
  # Calcular cumulante de orden 3
  for (i in 1:d) {
    
    for (j in 1:d) {
      
      for (k in 1:d) {
        
        K3_tensor[i, j, k] <- mean(Xc[, i] * Xc[, j] * Xc[, k])
        
      }
    }
  }
  
  # Aplanar el tensor K3 a una matriz (d^2 x d)
  
  # Cada fila corresponde a una combinación (i,j), y las columnas son k
  
  K3_matrix <- matrix(0, nrow = d^2, ncol = d)
  
  
  for (k in 1:d) {
    
    K3_matrix[, k] <- as.vector(K3_tensor[,,k])
    
  }
  
  return(as.matrix(K3_matrix))
}






#-------------------------------------------------------------------------------
#K3Z


K3Z<-function(er, lambda, omega, c, k){ 
  
  
  EW<-k*gamma(k+1/c)*gamma(1-1/c)/gamma(k+1)
  
  
  sigma<-EW*omega+lambda %*% t(lambda)
  
  
   eig<-eigen(sigma) 
   
   # Matriz diagonal con lambda^{-1/2}
   
   if(length(er)==1){
     
     Lambda_inv_sqrt<-(1 / sqrt(eig$values)) 
     
   }else{
     
     Lambda_inv_sqrt<-diag(1 / sqrt(eig$values))
     
     
     } 
   
   
   # Calcular Sigma^{-1/2} 
   
   
   Sigma_inv_sqrt<-eig$vectors %*% Lambda_inv_sqrt %*% t(eig$vectors) 
   
   
   nn<-Sigma_inv_sqrt%*% lambda
   
   
   Ip<-diag(length(er)) 
   
   
   r<-1 
   
   mu_prima_1<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1) 
   
   k1<-mu_prima_1 
   
   r<-2 
   
   mu_prima_2<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1) 
   
   k2<-mu_prima_2-mu_prima_1**2 
   
   r<-3 
   
   mu_prima_3<-k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1) 
   
   k3<-mu_prima_3-3*mu_prima_1*mu_prima_2+2*mu_prima_1^3 
   
   k3z<- as.matrix(kronecker((k3-(3*k2*k2)/(k1))*nn%*%t(nn),nn))+ 
     
     as.matrix(k2/k1*( kronecker(nn,Ip)+ as.vector(Ip)%*%t(nn)+ kronecker(Ip,nn)))
   
   
   return(k3z) }




#-------------------------------------------------------------------------------
#K3Zemp


K3Zemp <- function(X) {
  
  n <- nrow(X)
  d <- ncol(X)
  
  # -----------------------------
  # 1. Centrar los datos
  # -----------------------------
  mu <- colMeans(X)
  Xc <- scale(X, center = TRUE, scale = FALSE)
  
  # -----------------------------
  # 2. Calcular matriz de covarianza y blanqueo
  # -----------------------------
  S <- cov(Xc)
  S_inv_sqrt <- solve(sqrtm(S))  # requiere expm::sqrtm
  
  # -----------------------------
  # 3. Estandarizar los datos (z_i)
  # -----------------------------
 
  Z <- t(S_inv_sqrt %*% t(Xc))  # datos estandarizados (n x d)
  
  # -----------------------------
  # 4. Calcular tensor de cumulantes estandarizado
  # -----------------------------
  K3 <- array(0, dim = c(d, d, d))
  for (i in 1:d) {
    for (j in 1:d) {
      for (k in 1:d) {
        K3[i, j, k] <- mean(Z[, i] * Z[, j] * Z[, k])
      }
    }
  }
  
  # -----------------------------
  # 5. Aplanar el tensor a matriz (d^2 x d)
  # -----------------------------
  K3_matrix <- matrix(0, nrow = d^2, ncol = d)
  
 # rownames(K3_matrix) <- apply(expand.grid(1:d, 1:d), 1, 
                              # function(idx) paste0("(", idx[1], ",", idx[2], ")"))
  
  #colnames(K3_matrix) <- paste0("k", 1:d)
  
  for (k in 1:d) {
    K3_matrix[, k] <- as.vector(K3[,,k])
  }
  
 
  
  return(K3_matrix)
    
}







#-------------------------------------------------------------------------------
#probability mean-varianza normal inverse burr


pmvnib <- function(x, er, lambda, omega, c, k, n = 1e6,typerand= "Owen", r1 = 1, r2 = 2) {
  
  
  if(r1!=r2){

  d <- length(x)  # dimensión
  
  # 1. Variables Sobol para Y ~ N(0, Omega)
  
  u1 <- sobol(n, d = d, randomize = typerand, seed = r1, normal = FALSE)
  
  z <- qnorm(u1, mean = 0, sd = 1)      # matriz nxd de normales estándar

  # correlación según Omega
  
  l <- chol(omega)                       # descomposición de Cholesky
  
  
  y <- z %*% l                          # nxd, cada fila es un vector N(0, Omega)
  
  # 2. Variable de mezcla W ~ Inverse Burr(c, k)
  
  u2 <- sobol(n, d = 1, randomize = typerand, seed = r2, normal = FALSE)
  
  w <- ((u2)^(-1/k) - 1)^(-1/c)
  
  # 3. Generación de vectores X
  
  # expandir w a nxd para operar vectorialmente
  
  X <- matrix(rep(er, each = n), n, d, byrow = FALSE) +
    matrix(rep(lambda, each = n), n, d, byrow = FALSE) * w +
    sqrt(w) * y
  
  # 4. Probabilidad conjunta P(X1<=x1, ..., Xd<=xd)
  
   ind <- apply(X <= matrix(rep(x, each = n), n, d), 1, all)    #all → devuelve TRUE si todos los valores de la fila son TRUE.
 
   prob <- mean(ind)
  
   return(prob)
   
  }else{
    
    return("The seeds cannot be the same, since W and Y must be independent.")
  }
   
   
   
}





#-------------------------------------------------------------------------------
#cuantile mean-varianza normal inverse burr


qmvnib<-function(p, er, lambda, omega, c, k, n = 1e6,typerand= "Owen", r1 = 1, r2 = 2) {
  
  
  if(r1!=r2){
  
  u1 <- sobol(n, d = 1, randomize = typerand, seed = r1, normal = FALSE)
  
  y <- qnorm(u1, mean = 0, sd = sqrt(omega))
  
  u2 <- sobol(n, d = 1, randomize = typerand, seed = r2, normal = FALSE)
  
  w <- ((u2)^(-1/k) - 1)^(-1/c)
  
  x<-er + lambda * w + sqrt(w) * y
  
  x<-sort(x)
  
  return(x[ceiling(p*(n+1))])
  
  }else{
    
    return("The seeds cannot be the same, since W and Y must be independent.")
  }
  
  
  
}


#-------------------------------------------------------------------------------
#density mean-varianza normal inverse burr


#'
#'#ojo que es montecarlo
#'


dmvnmib<-function(x, er, lambda, omega, c, k, nMC = 5000) {
  
  
  
  w <- rinvburr(nMC, c, k)        
  dens <- sapply(x, function(xi) {
    
    mean(dnorm(xi, mean = er + lambda * w, sd = sqrt(omega * w)))
    
  })
  
  return(dens)
  
}



#-------------------------------------------------------------------------------
#ramdom mean-varianza normal inverse burr


rmvnib<-function(n, d=1,  er, lambda, omega, c, k) {
  
   
  u1 <- matrix(  runif(n*3,0,1)   , ncol = d, nrow = n)
  
  z <- qnorm(u1, mean = 0, sd = 1) 
  
  l <- chol(omega)                    
  
  y <- z %*% l                        
  
  u2 <-  runif(n,0,1)
  
  w <- ((u2)^(-1/k) - 1)^(-1/c)
  
  X <- matrix(rep(er, each = n), n, d, byrow = FALSE) +
    matrix(rep(lambda, each = n), n, d, byrow = FALSE) * w +
    sqrt(w) * y
  

  return(X)
  
}




#-------------------------------------------------------------------------------
#CVAR mean-varianza normal inverse burr


CVaR <- function(alpha,er, lambda, omega, c, k, n = 1e6,typerand= "Owen", r1 = 1, r2 = 2){
  
  
  if(r1!=r2){
    
  
  u1 <- sobol(n, d = 1, randomize = typerand, seed = r1, normal = FALSE)
  
  y <- qnorm(u1, mean = 0, sd = sqrt(omega))
  
  u2 <- sobol(n, d = 1, randomize = typerand, seed = r2, normal = FALSE)
  
  w <- ((u2)^(-1/k) - 1)^(-1/c)
  
  x<-er + lambda * w + sqrt(w) * y
  
  x<-sort(x)
  
  VaR <- x[ceiling(alpha*(n+1))] 
  
  CVaR <- mean(x[x <= VaR])  
  
  return(list(VaR = VaR, CVaR = CVaR))
  
  }else{
    
    return("The seeds cannot be the same, since W and Y must be independent.")
  }
  
  
}



#-------------------------------------------------------------------------------
#CVaRempirico


CVaRem <- function(alpha, x){
  
  n<-length(x)
  
  x<-sort(x)
  
  VaR <- x[ceiling(alpha*(n+1))] 
  
  CVaR <- mean(x[x <= VaR])  
  
  return(list(VaR = VaR, CVaR = CVaR))
  
}







#-------------------------------------------------------------------------------
# Univariate Model mvnmib
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
#model parameter

er<-0
lambda<-0.5
k<-5
c<-5
omega<-4

#-------------------------------------------------------------------------------
#random Sample


n<-1000000

x<-rmvnib(n,d=1, er, lambda, omega, c, k)
head(x)

#-------------------------------------------------------------------------------
#histogram


xgrid <- seq(-10, 60, length.out = 1000)
dens_est <- dmvnmib(xgrid,  er, lambda, omega, c, k)
hist(x,breaks = 200,probability = T)
lines(xgrid ,dens_est , col = "blue", lwd = 2)



#-------------------------------------------------------------------------------
#mean

#population 


emvnmib(er,lambda,EW(c,k))

#sample 

mean(x)


#-------------------------------------------------------------------------------
#variance

#population 


varmvnmib(EW(c,k),omega,VarW(c,k),lambda)


#sample

var(x)


#-------------------------------------------------------------------------------
#Probabilidad

#population 

pmvnib(0, er, lambda, omega, c, k,r1=1,r2=2)



#-------------------------------------------------------------------------------
#quantile


#population 

qmvnib(0.12477,er, lambda, omega, c, k,r1=1,r2=2)



#-------------------------------------------------------------------------------
#cumulante 3

#population 

K3X(er, lambda, omega, c, k)


#sample

K3Xemp(x)





#-------------------------------------------------------------------------------
#K3Z


#population 

K3Z(er, lambda, omega, c, k)



#sample

K3Zemp(x)



#-------------------------------------------------------------------------------
#Cvar


#population 

CVaR(0.05, er, lambda, omega, c, k,r1=1,r2=2)


#sample

CVaRem(0.05,x) 







#-------------------------------------------------------------------------------
# Multivariate Model mvnmib
#-------------------------------------------------------------------------------



#-------------------------------------------------------------------------------
#model parameter

er<- matrix(c(1,1), ncol = 1, nrow = 2)
er


k<-5
c<-5


var1=2
var2=2

rho=0.5

cov12=rho*sqrt(var1)*sqrt(var2)


omega<-matrix(c(var1,cov12,cov12,var2), ncol = 2, nrow = 2)
omega


eigomega=eigen(omega)

eigomega$values
eigomega$vectors


lambda<-matrix(eigomega$vectors[,1] ,ncol = 1 )
lambda

#-------------------------------------------------------------------------------
#random Sample


n<-100000

x<-rmvnib(n,d=2, er, lambda, omega, c, k)
head(x)






#-------------------------------------------------------------------------------
#mean

#population mean


emvnmib(er,lambda,EW(c,k))



#-------------------------------------------------------------------------------
#variance

#population variance

varmvnmib(EW(c,k),omega,VarW(c,k),lambda)


#-------------------------------------------------------------------------------
#probabilidad

xc<-matrix(c(1,2), ncol = 1, nrow = 2)
xc

pmvnib(xc, er, lambda, omega, c, k)


#-------------------------------------------------------------------------------
#K3X

k3x<-K3X(er, lambda, omega, c, k)
k3x

#-------------------------------------------------------------------------------
#K3Xemp.

K3Xemp(x)





#-------------------------------------------------------------------------------
#K3Z

K3Z(er, lambda, omega, c, k)


#-------------------------------------------------------------------------------
#KEZemp

K3Zemp(x)




#-------------------------------------------------------------------------------
#theom 1




t(k3x)%*%kronecker(lambda,lambda)



as.numeric((k3w(c,k)*(t(lambda)%*%lambda)**2+3*eigomega$values[1]*k2w(c,k)*(t(lambda)%*%lambda)))*lambda




#-------------------------------------------------------------------------------
#Inverse Burr
#-------------------------------------------------------------------------------


k<-5
c<-5




#-------------------------------------------------------------------------------
#random Sample


n=10000

w<-rinvburr(n,c,k)
w

#-------------------------------------------------------------------------------
#histogram


wgrid <- seq(0, 60, length.out = 10000)
dens_est <- dinvburr(wgrid,c,k)
hist(w,breaks = 200,probability = T)
lines(wgrid ,dens_est , col = "blue", lwd = 2)




#-------------------------------------------------------------------------------
#mean

#population mean


EW(c,k)

#sample mean

mean(w)


#-------------------------------------------------------------------------------
#variance

#population variance

VarW(c,k)


#sample variance

var(w)



#-------------------------------------------------------------------------------
#skewness mu3/sigma3


#sample skewness

skewness(w)


#-------------------------------------------------------------------------------
#kurtosis mu4/sigma4

#sample kurtosis

kurtosis(x)

























