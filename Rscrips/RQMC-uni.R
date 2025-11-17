
#-------------------------------------------------------------------------------
#library
#-------------------------------------------------------------------------------

#RQMC
library(qrng) 


#-------------------------------------------------------------------------------
#functions
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
#inverse burr W


rinvburr <- function(n, c, k){
  
  u=runif(n)
  
  ((u)^(-1/k) - 1)^(-1/c)
  
}    



#-------------------------------------------------------------------------------
#probability



pmvnib1<-function(x, er, lambda, omega, c, k, n=1e6,r=1) {
 
  
  u<-sobol(n, d=2, randomize = "digital.shift", seed = r, normal = FALSE)
  y <- qnorm(u[,1], mean = 0, sd = sqrt(omega))
  w <- ((u[,2])^(-1/k) - 1)^(-1/c)
  xx<-er + lambda * w + sqrt(w) * y
  
  return(mean(xx <=x  ))
  
}

#-------------------------------------------------------------------------------
#cuantile


qmvnib1<-function(p, er, lambda, omega, c, k, n=1e6,r=1) {
  
  
  u<-sobol(n, d=2, randomize = "digital.shift", seed = r, normal = FALSE)
  y <- qnorm(u[,1], mean = 0, sd = sqrt(omega))
  w <- ((u[,2])^(-1/k) - 1)^(-1/c)
  x<-er + lambda * w + sqrt(w) * y
  x<-sort(x)
  return(x[ceiling(p*(n+1))])
  
  
}



#-------------------------------------------------------------------------------
#ramdom


rmvnib1<-function(n, er, lambda, omega, c, k) {
  
  u<-runif(n,0,1)
  y <- qnorm(u, mean = 0, sd = sqrt(omega))
  u<-runif(n,0,1)
  w <- ((u)^(-1/k) - 1)^(-1/c)
  x<-er + lambda * w + sqrt(w) * y
  
  return(x)
  
  
}




#-------------------------------------------------------------------------------
#CVAR


CVaR <- function(alpha = 0.05, er, lambda, omega, c, k, n=1e6,r=1){
  
  u<-sobol(n, d=2, randomize = "digital.shift", seed = r, normal = FALSE)
  y <- qnorm(u[,1], mean = 0, sd = sqrt(omega))
  w <- ((u[,2])^(-1/k) - 1)^(-1/c)
  x<-er + lambda * w + sqrt(w) * y
  x<-sort(x)
  VaR <- x[ceiling(alpha*(n+1))] 
  CVaR <- mean(x[x <= VaR])                     
  return(list(VaR = VaR, CVaR = CVaR))
  
}



#-------------------------------------------------------------------------------
#CVaRempirico


CVaRem <- function(x, alpha = 0.05){
  
  n<-length(x)
  x<-sort(x)
  VaR <- x[ceiling(alpha*(n+1))] 
  CVaR <- mean(x[x <= VaR])                     
  return(list(VaR = VaR, CVaR = CVaR))

}




#-------------------------------------------------------------------------------
#calculos
#-------------------------------------------------------------------------------




#-------------------------------------------------------------------------------
#Probabilidad

er<-0
lambda<-2
omega<-4
c<-3
k<-3


pmvnib1(-0.9268108,er,lambda,omega,c,k)


#-------------------------------------------------------------------------------
#quantiles


qmvnib1(0.05,er,lambda,omega,c,k)




#-------------------------------------------------------------------------------
#CVaR


CVaR(0.05,er,lambda,omega,c,k)




#-------------------------------------------------------------------------------
#CVaRemp

x=rmvnib1(10000,er,lambda,omega,c,k)


CVaRem(x,0.05)






































#-------------------------------------------------------------------------------
#codigos originales
#------------------------------------------------------------------------------



#probabilidad a estimar

1-pnorm(3.2,5,3)


# Número de simulaciones
n=1000000

#-------------------------------------------------------------------------------
#Monte Carlo estándar
#-------------------------------------------------------------------------------

u_mc=runif(n)                      # Uniformes aleatorias
x_mc=qnorm(u_mc,5,3)  
x_mc
#Transformar a normal
p_mc=mean(x_mc >= 3.2) 
p_mc



se_mc=sqrt(p_mc*(1-p_mc)/n)  


#-------------------------------------------------------------------------------
# --- RQMC con Sobol ---
#-------------------------------------------------------------------------------


u_rqmc=sobol(n, dim = 1, scrambling = 1, normal = FALSE)
u_rqmc
x_rqmc=qnorm(u_rqmc,5,3)               
p_rqmc=mean(x_rqmc >= 3.2)  
p_rqmc


# Para error estándar, se repite varias veces (distintos scramble)
replicas=20

estimates=numeric(replicas)

for (r in 1:replicas) {
  u_rqmc=sobol(n, dim = 1, scrambling = 1, normal = FALSE)
  x_rqmc=qnorm(u_rqmc)
  estimates[r] <- mean(x_rqmc > 1.64)
}

se_rqmc=sd(estimates)
se_rqmc































#-------------------------------------------------------------------------------
#codigos originales



# Definimos parámetros
n <- 10000
mediay <- 0      # media de la normal
omega  <-  4.600655e-05     # varianza de la normal
er     <- 0.0002232273    # "media" del modelo
lamda  <- -0.0001894695    # parámetro multiplicativo
c <- 2.724232            # parámetro Burr
k <- 1.287431            # parámetro Burr

# Definir la función inverse Burr (la que pasaste antes)
inverse.burr <- function(u, c, k){
  ((u)^(-1/k) - 1)^(-1/c)
}

# Inicializar
x <- NULL
xp <- matrix(NA, ncol = 1, nrow = 1)

# Bucle de simulación
for (i in 1:n) {
  y <- rnorm(1, mean = mediay, sd = sqrt(omega))   # normal univariada
  w <- inverse.burr(runif(1, 0, 1), c, k)          # variable W
  
  xp[1,1] <- er + lamda * w + sqrt(w) * y          # modelo univariado
  
  x <- rbind(x, xp)
}




# Resultado
head(x)

# Probabilidad de que X <= 2.5
mean(x <=-0.007662453  )
