#-------------------------------------------------------------------------------
#Cargar librerias
#-------------------------------------------------------------------------------

#Graficos
library(ggplot2)
#Mean-Variance Mixture
library(nvmix)
#GARCH
library(rugarch)
#GARCH
library(qrmtools)
#Descargar datos
library(quantmod) 
#Extraer stock sp500
library(rvest)
#Pso
library(pso)



ticker=c("KO","MCD")

getSymbols(ticker, from="1975-01-01", to="2025-09-01",src="yahoo",periodicity="daily") 


y_1=as.numeric(KO$KO.Adjusted)
y_2=as.numeric(MCD$MCD.Adjusted)







x_1=log(y_1)
x_2=log(y_2)



dx_1=diff(x_1,lag = 1)
dx_2=diff(x_2,lag = 1)




dx=data.frame(dx_1=dx_1,dx_2=dx_2)







#-------------------------------------------------------------------------------
#Modelar ARIMA-GARCH
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
#Crear modelo para cada stock


uspec=ugarchspec(variance.model = list(model = "sGARCH",garchOrder = c(1, 1)),
                 mean.model=list(armaOrder = c(0,0)), distribution.model = "std")                




#-------------------------------------------------------------------------------
#Modelar ARIMA-GARCH


fit.ARMA.GARCH=fit_ARMA_GARCH(dx, ugarchspec.list = uspec, verbose = FALSE)                              



#Resultado
fit.ARMA.GARCH

#Resultado
fits=fit.ARMA.GARCH$fit 


#-------------------------------------------------------------------------------
#Modelar Zt 
#-------------------------------------------------------------------------------

#--------------------------------------------------------------------------------
#Varianza XT+1


#Extraer los residuos

#"""
#Divide por el sigma para cada periodo
#"""

resi=lapply(fits, residuals, standardize =TRUE) 




#-------------------------------------------------------------------------------
#Prediccion de la varianza para T+1



predic_1=ugarchforecast(fits[[1]], n.ahead = 10)
predic_2=ugarchforecast(fits[[2]], n.ahead = 10)


resi[[1]]=resi[[1]]*predic_1@forecast$sigmaFor[1]
resi[[2]]=resi[[2]]*predic_2@forecast$sigmaFor[1]

#-------------------------------------------------------------------------------  
#Armar estructura de datos
#-------------------------------------------------------------------------------

v=as.matrix(do.call(merge, resi))
colnames(v)=ticker

#matriz de correlación

cor(dx)


#Cambiar las perdidas a positivo

v=+1*v

v=as.matrix(v)
v

#-------------------------------------------------------------------------------
#Ajustar Modelo MVM
#-------------------------------------------------------------------------------


fit_custom=fit_mvm_invburr_mv2_ecme_custom(v, maxiter = 200, grid_len = 200)
print(fit_custom[c("mu","beta","Sigma","c","k")])
plot(fit_custom$loglik, type="l", main="Convergencia EM-ECME Inverse Burr (c,k)")




#-------------------------------------------------------------------------------
#uni
#-------------------------------------------------------------------------------



x <- as.numeric ((0.5)* v[,1] + (0.5) * v[,2])


#fit_uni <- fit_mvm_invburr_univar(x, maxiter = 200, grid_len = 150)
#print(fit_uni[c("mu","beta","sigma2","c","k")])
#plot(fit_uni$loglik, type="l", main="Convergencia EM-ECME Inverse Burr (univariado)")



# Ejemplo
xgrid <- seq(-0.8, 0.05, length.out = 1000)
dens_est <- d_mvm_invburr(xgrid, mu= 0.0002232273, beta= -0.0001894695, sigma2= 4.600655e-05, c= 2.724232, k=1.287431)


hist(x,breaks = 400,probability = T)
lines(xgrid ,dens_est , col = "blue", lwd = 2)

skewness(x)       

#cuando 0.5 * 0.5  skew   -0.2185284
#cuando -0.27  0.96  skew   0.06266847




#-------------------------------------------------------------------------------
#ajuste
#-------------------------------------------------------------------------------



aalpa = c(0.20,0.15,0.10,0.05,0.025,0.01,0.001,0.0001,0.00001)

quantile(x,0.15)


#-------------------------------------------------------------------------------
#probabilidad

# Ejemplo univariado del código original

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



proes=c(0.200047,0.1500157,0.1000626,0.05003132,0.02505481, 0.01002192, 0.001017852,0.0001565925,
       0.00007829)

plot(proes,  aalpa )


#-------------------------------------------------------------------------------
#cuantiles
#-------------------------------------------------------------------------------




inverse.burr = function(u, c, k){
  
  ((u)^(-1/k) - 1)^(-1/c)
  
}     




mu=0.0002232273 
lamnda=-0.0001894695
k=1.287431
c=2.724232
sigma=sqrt(4.600655e-05)



 

#-------------------------------------------------------------------------------
#random Sample

n=1000000

w=inverse.burr(runif(n,0,1),c,k)

z=rnorm(n,0,sigma)

#x=mu+lamnda*sqrt(w)+sqrt(w)*z
xss=mu+lamnda*w+sqrt(w)*z


quantile(xss,0.01)

quantile(x,0.001)


#-------------------------------------------------------------------------------
#CVaR

# Función para CVaR empírico
CVaR <- function(x, alpha = 0.05){
  # x = muestra de rendimientos/pérdidas
  # alpha = nivel de significancia (ej: 0.05)
  
  VaR <- quantile(x, probs = alpha, type = 7)   # VaR empírico
  CVaR <- mean(x[x <= VaR])                     # promedio de las pérdidas en cola
  return(list(VaR = VaR, CVaR = CVaR))
}


CVaR(xss, alpha = 0.0001)

CVaR(x, alpha = 0.0001)




#-------------------------------------------------------------------------------
#AD



# Paquetes
# install.packages("goftest")
library(goftest)

# --------------------------
# Generador de variable W ~ Inverse Burr(c,k)
rinvburr <- function(n, c, k){
  u <- runif(n)
  ((u^(-1/k) - 1)^(-1/c))
}

# Generador de X ~ NMVM-Inverse Burr univariado
rnmvm_invburr <- function(n, mu, lambda, sigma, c, k){
  W <- rinvburr(n, c, k)
  Z <- rnorm(n, mean = 0, sd = sigma)
  X <- mu + lambda * W + sqrt(W) * Z
  return(X)
}

# --------------------------
# Aproximación Monte Carlo de la CDF
pnmvm_invburr <- function(q, mu, lambda, sigma, c, k, n_mc = 1e6){
  # Simulamos muchos X
  Xsim <- rnmvm_invburr(n_mc, mu, lambda, sigma, c, k)
  # CDF empírica
  sapply(q, function(qq) mean(Xsim <= qq))
}





# --------------------------
# Aplicamos Anderson-Darling test
ad.test(x, null = pnmvm_invburr, mu=0.0002232273 , lambda=-0.0001894695,
        sigma=sqrt(4.600655e-05), c=2.724232, k=1.287431)












#-------------------------------------------------------------------------------
#repli
#-------------------------------------------------------------------------------





#-------------------------------------------------------------------------------
#Model 
#-------------------------------------------------------------------------------

er=matrix(c(-2.532108e-05, -1.489796e-04), ncol = 1, nrow = 2)
er


lamda=matrix(c( -4.96296e-06, 5.93437e-05), ncol = 1, nrow = 2)
lamda




var1=6.354008e-05
var2=6.226806e-05



cov12=2.465334e-05

omega=matrix(c(var1,cov12,cov12,var2), ncol = 2, nrow = 2)
omega



eig=eigen(omega)

eig$values
alphae=3
eig$vectors





mediay=matrix(c(0,0), ncol = 1, nrow = 2)
mediay


c= 2.597317
k= 1.337223


#-------------------------------------------------------------------------------
#Mean and cov
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
#mean

r=1
EW=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)

mu=er+lamda*EW
mu


#-------------------------------------------------------------------------------
#cov


r=1

mu_prima_1=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)

r=2

mu_prima_2=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
mu_prima_2

VaRW=mu_prima_2-mu_prima_1**2


sigma=EW*omega+lamda %*% t(lamda)
sigma


#-------------------------------------------------------------------------------
#generar muestra

x=v
x



#-------------------------------------------------------------------------------
#estimation
#-------------------------------------------------------------------------------

mu
mean(x[,1])
mean(x[,2])


sigma
var(x[,1])
var(x[,2])
cov(x[,1],x[,2])

skewness(x[,1])
skewness(x[,2])


kurtosis(x[,1])
kurtosis(x[,2])

#-------------------------------------------------------------------------------
#kumulants

m1=mean(x[,1])                        # Primer momento (media)
m2=mean((x[,1] - m1)^2)              # Segundo momento centrado (varianza)
m3=mean((x[,1] - m1)^3)              # Tercer momento centrado
m4=mean((x[,1] - m1)^4)              # Cuarto momento centrado

# Cumulantes (fórmulas explícitas)
k1=m1                            # Primer cumulante = media
k2=m2                            # Segundo cumulante = varianza
k3=m3                            # Tercer cumulante = m3
k4=m4 - 3*m2^2                   # Cuarto cumulante

c(k1, k2, k3, k4)





m1=mean(x[,2])                        # Primer momento (media)
m2=mean((x[,2] - m1)^2)              # Segundo momento centrado (varianza)
m3=mean((x[,2] - m1)^3)              # Tercer momento centrado
m4=mean((x[,2] - m1)^4)              # Cuarto momento centrado

# Cumulantes (fórmulas explícitas)
k1=m1                            # Primer cumulante = media
k2=m2                            # Segundo cumulante = varianza
k3=m3                            # Tercer cumulante = m3
k4=m4 - 3*m2^2                   # Cuarto cumulante

c(k1, k2, k3, k4)








#-------------------------------------------------------------------------------
#whitening
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
#1 forma

whiteningMatrix(sigma, method = "ZCA")



#-------------------------------------------------------------------------------
#2 forma




eig=eigen(sigma)

eig$values
eig$vectors

# Matriz diagonal con lambda^{-1/2}
Lambda_inv_sqrt=diag(1 / sqrt(eig$values))
Lambda_inv_sqrt

# Calcular Sigma^{-1/2}
Sigma_inv_sqrt=eig$vectors %*% Lambda_inv_sqrt %*% t(eig$vectors)

# Mostrar resultado
Sigma_inv_sqrt

#-------------------------------------------------------------------------------
#transformar la muestra



z1=(x[,1]-mu[1,1])*Sigma_inv_sqrt[1,1]+(x[,2]-mu[2,1])*Sigma_inv_sqrt[1,2]
z2=(x[,1]-mu[1,1])*Sigma_inv_sqrt[2,1]+(x[,2]-mu[2,1])*Sigma_inv_sqrt[2,2]

z=as.matrix(cbind(z1,z2))
head(z)

plot(z[,1],z[,2])


mu
mean(z[,1])
mean(z[,2])


sigma
var(z[,1])
var(z[,2])

cov(z[,1],z[,2])


skewness(x[,1])
skewness(z[,1])

skewness(x[,2])
skewness(z[,2])


kurtosis(x[,1])
kurtosis(z[,1])

kurtosis(x[,2])
kurtosis(z[,2])


#-------------------------------------------------------------------------------
#kumulants

m1=mean(z[,1])                        # Primer momento (media)
m2=mean((z[,1] - m1)^2)              # Segundo momento centrado (varianza)
m3=mean((z[,1] - m1)^3)              # Tercer momento centrado
m4=mean((z[,1] - m1)^4)              # Cuarto momento centrado

# Cumulantes (fórmulas explícitas)
k1=m1                            # Primer cumulante = media
k2=m2                            # Segundo cumulante = varianza
k3=m3                            # Tercer cumulante = m3
k4=m4 - 3*m2^2                   # Cuarto cumulante

c(k1, k2, k3, k4)
skewness(z[,1])
skewness(x[,1])




m1=mean(z[,2])                        # Primer momento (media)
m2=mean((z[,2] - m1)^2)              # Segundo momento centrado (varianza)
m3=mean((z[,2] - m1)^3)              # Tercer momento centrado
m4=mean((z[,2] - m1)^4)              # Cuarto momento centrado

# Cumulantes (fórmulas explícitas)
k1=m1                            # Primer cumulante = media
k2=m2                            # Segundo cumulante = varianza
k3=m3                            # Tercer cumulante = m3
k4=m4 - 3*m2^2                   # Cuarto cumulante

c(k1, k2, k3, k4)
skewness(z[,2])
skewness(x[,2])

#-------------------------------------------------------------------------------
#K3X
#-------------------------------------------------------------------------------



r=1

mu_prima_1=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
k1=mu_prima_1


r=2

mu_prima_2=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
mu_prima_2

k2=mu_prima_2-mu_prima_1**2


r=3

mu_prima_3=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)

k3=mu_prima_3-3*mu_prima_1*mu_prima_2+2*mu_prima_1^3


K3X=kronecker(k3*(lamda %*%t(lamda)),lamda)+
  
  kronecker(k2*lamda,omega)+
  
  (k2*as.vector(omega))%*%t(lamda)+
  
  kronecker(k2*omega,lamda)

K3X



#-------------------------------------------------------------------------------
#K3Z
#-------------------------------------------------------------------------------


nn=Sigma_inv_sqrt%*%lamda
Ip=diag(2)


K3Z=kronecker((k3-(3*k2*k2)/(k1))*nn%*%t(nn),nn)+
  
  k2/k1*(  kronecker(nn,Ip)+ as.vector(Ip)%*%t(nn)+   kronecker(Ip,nn))

K3Z


#-------------------------------------------------------------------------------
#theorem 1
#-------------------------------------------------------------------------------

t(K3X)%*%kronecker(lamda,lamda)

as.numeric((k3*(t(lamda)%*%lamda)**2+3*alphae*k2*(t(lamda)%*%lamda)))*lamda


#-------------------------------------------------------------------------------
#theorem 2
#-------------------------------------------------------------------------------

v=matrix(c(3/5,4/5), ncol = 1, nrow = 2)
norm(v,type="2")

v=matrix(c(-1,0), ncol = 1, nrow = 2)
norm(v,type="2")


v=matrix(c(0,1), ncol = 1, nrow = 2)
norm(v,type="2")


v=matrix(c(sin(23.5),cos(23.5)), ncol = 1, nrow = 2)
norm(v,type="2")


#maximiza skewness

v=(Sigma_inv_sqrt%*%lamda)/as.numeric(sqrt(t(lamda)%*%solve(sigma)%*%lamda))
norm(v,type="2")


v


kronecker(t(v),t(v))%*% K3Z %*% v
skewness(v[1]*z[,1]+v[2]*z[,2])

lamtsigmain=t(lamda) %*% solve(sigma)
lamtsigmain
#norm(lamtsigmain,type="2")

skewness(lamtsigmain[1,1]*x[,1]+lamtsigmain[1,2]*x[,2])



lamtoemgain=t(lamda) %*% solve(omega)
lamtoemgain
#norm(lamtsigmain,type="2")

skewness(lamtoemgain[1,1]*x[,1]+lamtoemgain[1,2]*x[,2])



#esto es lo que no me da

(k3-((3*k2*k2)/(k1)) )*((t(nn)%*%v)**3) + ((3*k2)/(k1)) * (t(v)%*%nn)**2

((t(v)%*%nn)**2)*((k3-((3*k2^2)/k1))*t(nn)%*%v+(3*k2/k1))




