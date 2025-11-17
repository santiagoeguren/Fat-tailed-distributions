
#-------------------------------------------------------------------------------
#library
#-------------------------------------------------------------------------------

#RQMC
library(qrng) 
#Owen
library(spacefillr) 


#-------------------------------------------------------------------------------
#modelo 
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
#d=1



x<-sobol(100, d = 1,randomize = "none")


x1<-x[-1]
x2<-x[-100]

plot(x1,x2)

x<-sobol(100, d = 1,randomize = "digital.shift")


x1<-x[-1]
x2<-x[-100]

plot(x1,x2)


x<-sobol(100, d = 1,randomize = "Owen")

x1<-x[-1]
x2<-x[-100]

plot(x1,x2)





#-------------------------------------------------------------------------------
#owen
#------------------------------------------------------------------------------


 # reproducibilidad

# 1) Generar primeros 4 puntos Sobol (sin aleatorizar)
n <- 4
x_sobol <- sobol(n = n, d = 1, randomize = FALSE)

x_sobol <- as.numeric(x_sobol)

x_sobol 




# 2) Función para extraer bits fraccionarios
frac_to_bits <- function(x, k = 6){
  bits <- floor(x * 2^(1:k)) %% 2
  return(bits)
}

frac_to_bits(0.25)



# 3) Función que genera una permutación aleatoria {0,1} -> {0,1}
random_perm <- function(){
  
  
  r=runif(1)
  
  if ( r< 0.5) {
    
    return(function(b) b)           # identidad
  
    } else {
  
        return(function(b) 1 - b)       # swap
  }
}






# 4) Crear permutaciones aleatorias
perm_root <- random_perm()   # en la raíz
perm_b1_0  <- random_perm()  # rama donde b1=0
perm_b1_1  <- random_perm()  # rama donde b1=1


hhh=NULL
i=1

while (i<=1000) {
  
  hhh[i]=perm_b1_1(1)
  
  i=i+1
  
}

hhh












# 5) Aplicar scrambling (solo primeros 2 bits jerárquicos)
kbits <- 6
out <- data.frame(i = 1:n, sobol = x_sobol)



bits_list <- lapply(x_sobol, function(x) frac_to_bits(x, kbits)) #guardas los bits originales
scrambled_bits_list <- list()
scrambled_values <- numeric(n)


i=1



bits <- bits_list[[i]]
bits
b1 <- bits[1]
b1
b2 <- bits[2]
b2
rest <- bits[3:kbits]
rest



# nivel raíz
b1p <- perm_root(0)
b1p







# nivel dependiente de b1 original

if(b1 == 0){
  b2p <- perm_b1_0(b2)    # perm_b1_0  <- random_perm()  # rama donde b1=0
} else {
  b2p <- perm_b1_1(b2)    # perm_b1_1  <- random_perm()  # rama donde b1=1
}




 
 
 


for(i in 1:n){
  bits <- bits_list[[i]]
  b1 <- bits[1]
  b2 <- bits[2]
  rest <- bits[3:kbits]
  
  # nivel raíz
  b1p <- perm_root(b1)
  # nivel dependiente de b1 original
  if(b1 == 0){
    b2p <- perm_b1_0(b2)
  } else {
    b2p <- perm_b1_1(b2)
  }
  
  newbits <- c(b1p, b2p, rest)
  scrambled_bits_list[[i]] <- newbits
  scrambled_values[i] <- sum(newbits * 2^(- (1:kbits)))
}

# 6) Mostrar resultados
out$bits_orig <- sapply(bits_list, function(v) paste(v, collapse=""))
out$bits_scrambled <- sapply(scrambled_bits_list, function(v) paste(v, collapse=""))
out$scrambled <- scrambled_values

print(out)

# 7) Mostrar en forma legible
cat("\n=== Tabla detallada ===\n")
for(i in 1:n){
  cat(sprintf("p%d: Sobol=%.6f | Orig bits=%s -> Scrambled=%s | Scrambled dec=%.6f\n",
              i, out$sobol[i], out$bits_orig[i], out$bits_scrambled[i], out$scrambled[i]))
}




















#-------------------------------------------------------------------------------
#Multivariado
#-------------------------------------------------------------------------------


library(mvtnorm)     # Para normales multivariadas


# --- Parámetros ---
d <- 2
n <- 100000
rho <- 0.5   # correlación común

# Matriz de covarianza con varianza = 2
Sigma <- matrix(rho, d, d)
diag(Sigma) <- 1
Sigma <- 2 * Sigma   # varianza marginal = 2

mu <- rep(5, d)      # vector de medias

# --- Valor de referencia usando integración adaptativa ---
true_val <- pmvnorm(upper = rep(2.5, d), mean = mu, sigma = Sigma)[1]
#true_val <- pmvnorm(lower = rep(2.5, d), mean = mu, sigma = Sigma)[1]
true_val


# --- Monte Carlo estándar ---
U_mc <- matrix(runif(n*d), n, d)     # uniformes
Z_mc <- qnorm(U_mc)                  # normales estándar indep
X_mc <- Z_mc %*% chol(Sigma) + matrix(mu, n, d, byrow = TRUE)
X_mc 
p_mc <- mean(apply(X_mc, 1, function(x) all(x < 2.5)))
p_mc

se_mc <- sqrt(p_mc * (1 - p_mc) / n)

# --- RQMC con Sobol ---
replicas <- 200
estimates <- numeric(replicas)

for (r in 1:replicas) {
  U_rqmc <- sobol(n, dim = d, scrambling = 1, seed = r, normal = FALSE)
  Z_rqmc <- qnorm(U_rqmc)
  X_rqmc <- Z_rqmc %*% chol(Sigma) + matrix(mu, n, d, byrow = TRUE)
  estimates[r] <- mean(apply(X_rqmc, 1, function(x) all(x <= 2.5)))
}

estimates

p_rqmc <- mean(estimates)
p_rqmc
se_rqmc <- sd(estimates)

# --- Resultados ---
cat("Estimación Monte Carlo : ", p_mc, " ± ", se_mc, "\n")
cat("Estimación RQMC        : ", p_rqmc, " ± ", se_rqmc, "\n")
cat("Valor exacto (mvtnorm) : ", true_val, "\n")










help("sobol")

n<-20

a=sobol(n, dim = 1,  normal = FALSE,seed=1)
a


b=sobol(n, dim = 1,  normal = FALSE,seed=10)
b


