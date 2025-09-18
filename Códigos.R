##Limpeza dos Dados

dados <- read_delim("MICRODADOS_ENEM_2023.csv", delim = ";", col_select = c("TP_FAIXA_ETARIA", "TP_SEXO", "TP_ESTADO_CIVIL", "TP_COR_RACA", "TP_NACIONALIDADE", "TP_ST_CONCLUSAO", "TP_ANO_CONCLUIU", "TP_ESCOLA", "TP_ENSINO", "IN_TREINEIRO", "SG_UF_ESC", "NU_NOTA_CN", "NU_NOTA_CH", "NU_NOTA_LC", "NU_NOTA_MT", "NU_NOTA_REDACAO", paste0("Q00",1:9), paste0("Q0", 10:25)))

dados <- dados %>% mutate("Media_Enem" =
                            (NU_NOTA_CN + NU_NOTA_CH + NU_NOTA_LC + NU_NOTA_MT + NU_NOTA_REDACAO)/5
) %>% filter(!(is.na(Media_Enem)))

dados <- dados %>% filter(
  !(NU_NOTA_CN == 0 | NU_NOTA_CH == 0 | 
      NU_NOTA_LC == 0 | NU_NOTA_MT == 0)
)

dados %>% mutate("Media_Enem" = (NU_NOTA_CN + NU_NOTA_CH + NU_NOTA_LC + NU_NOTA_MT + NU_NOTA_REDACAO)/5) %>% 
  ggplot(aes(x = Media_Enem)) +
  geom_density()

#Graficos para selecao incial de variaveis
for (i in c(1:11, 17:41)) {
  print(dados %>% ggplot(aes(x = as.factor(dados[[i]]), y = Media_Enem)) +
          geom_boxplot() +
          labs(title = colnames(dados)[i]))
}

##Análise Descritiva

library(gridExtra)
dados <- read_csv("Dados_ENEM_Limpos2023.csv")
colnames(dados) <- c("Faixa Etaria", "Cor/Raca", "Escola", "Moradores", "Renda", "Empregado(a)", "Computador", "Internet", "Media Enem", "Escolaridade da Mae")

dados <- dados %>% mutate(`Escolaridade da Mae` = case_when(
  `Escolaridade da Mae` == "Ensino Medio Completo" ~ "EM Completo",
  `Escolaridade da Mae` == "Ensino Medio Incompleto/Sem Informacao" ~ "EM Incomp/Sem Info",
  TRUE ~ `Escolaridade da Mae`
))

dados <- dados %>% mutate(Renda = case_when(
  Renda == "Intermediario" ~ "De 5280 ate 11880",
  TRUE ~ Renda
))

dados$Moradores <- ifelse(dados$Moradores == "mais que 5", "Maior que 5", dados$Moradores)
dados$Computador <- ifelse(dados$Computador == "Mais de 1", "Mais que 1", dados$Computador)

b1 <- ggplot(dados, aes(x = factor(`Faixa Etaria`, levels = c("Menor ou igual a 25", "Maior que 25" )), `Media Enem`)) + 
  geom_boxplot(color = "black", fill = "#1E90FF")+ 
  labs(x = "Faixa Etaria")+
  theme_bw()

b2 <- ggplot(dados, aes(x = factor(`Cor/Raca`, levels = c("Nao declarado", "Indigena", "Preto/Pardo", "Amarelo", "Branco")), `Media Enem`)) + 
  geom_boxplot(color = "black", fill = "#1E90FF")+ 
  labs(x = "Cor/Raca") +
  theme_bw()

b3 <- ggplot(dados, aes(x = factor(Escola, levels = c("Nao respondeu", "Publica", "Privada")), `Media Enem`)) + 
  geom_boxplot(color = "black", fill = "#1E90FF")+ 
  labs(x = "Escola")+ 
  theme_bw()

b4 <- ggplot(dados, aes(factor(Moradores, levels = c("Menor ou igual a 5", "Maior que 5")), `Media Enem`)) + 
  geom_boxplot(color = "black", fill = "#1E90FF")+ 
  labs(x = "Moradores")+
  theme_bw()

b5 <- ggplot(dados, aes(factor(Renda, levels = c("Ate 5280", "De 5280 ate 11880", "A partir de 11880")), `Media Enem`)) + 
  geom_boxplot(color = "black", fill = "#1E90FF")+ 
  labs(x = "Renda") +
  theme_bw()

b6 <- ggplot(dados, aes(factor(`Empregado(a)`, levels = c("Nao", "Sim")), `Media Enem`)) + 
  geom_boxplot(color = "black", fill = "#1E90FF")+ 
  labs(x = "Empregado") +
  theme_bw()

b7 <- ggplot(dados, aes(factor(Computador, levels = c("0", "1", "Mais que 1")), `Media Enem`)) + 
  geom_boxplot(color = "black", fill = "#1E90FF")+ 
  labs(x = "Computador")+
  theme_bw()

b8 <- ggplot(dados, aes(factor(Internet, levels = c("Nao", "Sim")), `Media Enem`)) + 
  geom_boxplot(color = "black", fill = "#1E90FF")+ 
  labs(x= "Internet")+
  theme_bw()

b9 <- ggplot(dados, aes(x = factor(`Escolaridade da Mae`, levels = c("Nunca Estudou", "EM Incomp/Sem Info", "EM Completo", "Ensino Superior")), `Media Enem`)) + 
  geom_boxplot(color = "black", fill = "#1E90FF")+ 
  labs(x = "Escolaridade da Mae") +
  theme_bw()
b9

grid.arrange(b1, b2, b3, b4, b5, b6, b7, b8, b9, ncol = 3)

##Separação Treino e Teste

set.seed(1234)
indicies <- sample(seq(nrow(dados_analise)), 0.9*nrow(dados_analise))
dados_teste <- dados_analise[-indicies,]
dados_treino <- dados_analise[indicies,]
dados_analise <- dados_treino  

#Salvar arquivo
write_csv(dados_teste, "Dados_teste_me705")

##Amostrador de Gibbs

library(MASS)
library(mvtnorm)
library(MCMCpack)
library(future)

X <- model.matrix( lm(Media_Enem ~ ., dados_analise) )
Y <- dados_analise$Media_Enem
nu <- 2.5
lambda <- 3362.4

#Amostrador de Gibbs
Amostrador_Gibbs <- function(Y, X, n_iter, nu, lambda, tau, c, beta, sigma2, gamma) {
  
  n <- nrow(X)
  p <- ncol(X)
  
  beta_amostra <- matrix(NA, nrow = n_iter, ncol = p)
  sigma2_amostra <- matrix(NA, nrow = n_iter, ncol = 1)
  gamma_amostra <- matrix(NA, nrow = n_iter, ncol = p)
  
  XtX <- t(X)%*%X
  XtY <- t(X)%*%Y
  
  beta_amostra[1,] <- beta
  sigma2_amostra[1,] <- sigma2
  gamma_amostra[1,] <- gamma
  
  for (i in 2:n_iter) {
    
    #Atualizar Beta
    D_inv2 <- diag((gamma * c * tau + (1 - gamma) * tau)^(-2))
    A_inv <- solve( (XtX)/sigma2 +  D_inv2 )
    beta <- as.vector(rmvnorm(1, (A_inv%*%XtY)/sigma2, A_inv))
    
    #Atualizar Sigma2
    sigma2 <- rinvgamma(1, n/2 + nu, (t(Y - X%*%matrix(beta))%*%(Y - X%*%matrix(beta)))/2 + nu*lambda)
    
    #Atualizar Gammas
    for (j in 1:p) {
      gamma[j] <- 1
      D2 <- diag((gamma * c * tau + (1 - gamma) * tau)^(2))
      a <- dmvnorm(beta, mean = rep(0, p), sigma = D2)
      gamma[j] <- 0
      D2 <- diag((gamma * c * tau + (1 - gamma) * tau)^(2))
      b <- dmvnorm(beta, mean = rep(0, p), sigma = D2)
      gamma[j] <- rbinom(1, 1, a/(a+b))
    }
    
    #Guardar nas matrizes
    beta_amostra[i,] <- beta
    sigma2_amostra[i,1] <- sigma2
    gamma_amostra[i,] <- gamma
  }
  return(list("beta" = beta_amostra,
              "sigma2" = sigma2_amostra,
              "gamma" = gamma_amostra))
}

set.seed(1234)

#Programacao em paralelo para gerar as duas cadeias mais rapido
plan(multisession, workers = 2)

# Disparar as duas tarefas em background
fut1 <- future({
  Amostrador_Gibbs(Y, X, 30000, 2.5, 3362.4, 5, 30, rep(0, 18), 3000, rep(1, 18))
})

fut2 <- future({
  Amostrador_Gibbs(Y, X, 30000, 2.5, 3362.4, 5, 30, lm(Y ~ X-1)$coefficient, 6000, rep(0, 18))
})

res1 <- value(fut1)
res2 <- value(fut2)

#Salvar os valores finais

for(i in 1:3){
  cad1 <- res1[[i]] %>% as_tibble()
  cad2 <- res2[[i]] %>% as_tibble()
  
  write_csv(cad1, paste0("cad1_", as.character(i)))
  write_csv(cad2, paste0("cad2_", as.character(i)))
}
system("shutdown -s -t 0")

##Diagnóstico de Convergência

#Leitura dos dados obtidos com Gibbs
nome_beta <- c()
nome_gama <- c()
for (i in 0:17){
  nome_beta <- c(nome_beta,paste0("Beta", as.character(i)))
  nome_gama <- c(nome_gama,paste0("Gama", as.character(i)))
}

cad1_beta <- read_csv("cad1_1", skip = 1,col_names = nome_beta)
cad2_beta <- read_csv("cad2_1", skip = 1, col_names = nome_beta)

cad1_sigma <- read_csv("cad1_2", skip = 1, col_names = "Sigma")
cad2_sigma <- read_csv("cad2_2", skip = 1, col_names = "Sigma")

cad1_gama <- read_csv("cad1_3", skip = 1, col_names = nome_gama)
cad2_gama <- read_csv("cad2_3", skip = 1, col_names = nome_gama)

#Ajustes para graficos

cadeia1 <- add_column(cad1_beta, cad1_sigma)
cadeia2 <- add_column(cad2_beta, cad2_sigma)

data_graf <- add_column(cad1_beta, cad1_sigma)
data_graf_temp <- add_column(cad2_beta, cad2_sigma)

data_graf <- data_graf %>% add_row(data_graf_temp) %>% 
  add_column(cadeia = c(rep("Cadeia_1",nrow(cad1_beta)), rep("Cadeia_2",nrow(cad1_beta))),
             index = rep(1:nrow(cad1_beta), 2))

#Graficos de convergencia

for (i in 1:(ncol(data_graf)-2)){
  varnome <- colnames(data_graf[i])
  graf <- ggplot(data = data_graf, 
                 aes_string(x = "index", y = varnome, color = "cadeia")) +
    geom_line() + theme_bw()
  assign(paste0("graf1_", as.character(i)), graf)
}

# "Zoom" nas primeiras 30 iteracoes iniciais
for (i in 1:(ncol(data_graf)-2)){
  varnome <- colnames(data_graf[i])
  graf <- ggplot(data = data_graf %>% filter(index <= 30), 
                 aes_string(x = "index", y = varnome, color = "cadeia")) +
    geom_line() + theme_bw()
  assign(paste0("graf2_", as.character(i)), graf)
}

# Avaliar as cadeias com maior variancia 
dados_var <- data_graf %>% filter(index <= 30)
variancias <- tibble(var = numeric(), parametro = character())

for (i in 1:19) {
  varnome <- colnames(dados_var)[i]
  varvalor <- var(dados_var[[i]]) %>% as.numeric()
  nova_linha <- tibble(var = varvalor, parametro = varnome)
  variancias <- bind_rows(variancias, nova_linha)
}
variancias %>% arrange(desc(var)) %>% head(3)

#Selecao de variaveis
gamas <- add_row(cad1_gama, cad2_gama)
linha_mais_frequente <- gamas %>%
  group_by(across(everything())) %>%  
  count(name = "frequencia") %>%      
  arrange(desc(frequencia)) %>% head(1)                            
modelo_final <- c()
for (i in 1:18){
  if (linha_mais_frequente[[1,i]] == 1){
    modelo_final <- c(modelo_final, nome_beta[i])
  }
}
modelo_final

#ACF
par(cex.main = 2)  

for (i in 1:length(modelo_final)){
  acfi <- acf(cad1_beta[modelo_final[i]], lag.max = 20, plot = TRUE,
              cex.axis = 1.3, cex.lab = 1.5,
              main = paste0("Cadeia 1 ", modelo_final[i]), font.lab = 2)
  assign(paste0("acf1_", modelo_final[i]), acfi)
}

for (i in 1:length(modelo_final)){
  acfi <- acf(cad2_beta[modelo_final[i]], lag.max = 20, plot = TRUE,
              cex.axis = 1.3, cex.lab = 1.5,
              main = paste0("Cadeia 2 ", modelo_final[i]), font.lab = 2)
  assign(paste0("acf2_", modelo_final[i]), acfi)
}

# para plotar: plot(acf_Betai)

#Estatistica R_chapeu
cadeia1 <- add_column(cad1_beta, cad1_sigma, cad1_gama)
cadeia2 <- add_column(cad2_beta, cad2_sigma, cad2_gama)
n <- nrow(cad1_beta)

#Media dentro de cada cadeia
mdc1 <- apply(cadeia1, 2, mean)
mdc2 <- apply(cadeia2, 2, mean)

#Medias gerais
mg <- c()
for (i in 1:37){
  mg <- c(mg, (mdc1[i]+mdc2[i])/2)
}

#Variancia entre as cadeias
B <- c()
for (i in 1:37){
  B <- c(B, n*((mdc1[i] - mg[i])**2+(mdc2[i] - mg[i])**2))
}

#Variancia dentro das cadeias
W <- c()
for (i in 1:37){
  si2_1 <- 1/(n-1)*sum((cadeia1[i] - mdc1[i])**2) 
  si2_2 <- 1/(n-1)*sum((cadeia2[i] - mdc2[i])**2)
  W <- c(W, 0.5*((si2_2)**2 + (si2_1)**2))
}

#Variancia marginal
V <- c()
for (i in 1:37){
  V <- c(V, ((n-1)/n) * W[i] + (1/n) * B[i])
}

#R_chapeu
R <- c()
for (i in 1:37){
  R <- c(R, (V[i]/W[i])**0.5)
}
R 

R <- tibble(parametro = c(nome_beta, "Sigma2", nome_gama),valor = R) 

#Salvar arquivo
write_csv(R, "R_chapeu.csv")

#Grafico de sequencia para gamma

data_graf <- cad1_gama %>% add_row(cad2_gama) %>% 
  add_column(cadeia = c(rep("Cadeia_1",nrow(cad1_beta)), rep("Cadeia_2",nrow(cad1_beta))),
             index = rep(1:nrow(cad1_beta), 2))



for (i in 1:(ncol(data_graf)-2)){
  varnome <- colnames(data_graf[i])
  graf <- ggplot(data = data_graf, 
                 aes_string(x = "index", y = varnome, color = "cadeia")) +
    geom_line() + theme_bw()
  assign(paste0("grafg_", as.character(i)), graf)
}

##Obtendo previsões

#Selecionar apenas as linhas que tem o modelo mais provavel
modelo <- "111100111110111111"
linhas_modelo <- (apply(gammas, 1, function(x) paste0(x, collapse = "")) == modelo)
linhas_selecionadas <- gammas[linhas_modelo, ]

#Selecionar betas e sigma
nrow(betas)
betas <- betas[linhas_modelo,]
sigma <- sigma[linhas_modelo,]

#Remover betas que sao 0 (Beta 4, Beta 5 e Beta 11 (V5, V6, V12)) para reagrupamento 
betas_atualizados <- betas %>% select(-c(5, 6, 12))
sigma_atualizados <- sigma

#Importar os dados de treino
dados_analise <- read_csv("Dados_teste_me705.unknown")

#Construir a matriz X 
X <- model.matrix(lm(Media_Enem ~ ., dados_analise))
X <- X[,-c(5, 6, 12)] #betas 4, 5 e 11 removidos

#Para cada amostra da posteriori, Y ~ N(XB, I.sigma2)

#Paralelizar para reduzir tempo de processamento computacional
library(foreach)
library(doParallel)
detectCores()
cores <- detectCores()
cl <- makeCluster(cores -1)
registerDoParallel()

set.seed(1234)
y_rep <- list()
y_rep <- foreach(i = 1:nrow(betas_atualizados)) %dopar% {
  y_rep_i <- matrix(NA, nrow = 1, ncol = nrow(dados_analise))
  XB <- X %*% t(as.matrix(betas_atualizados[i,]))
  for (j in 1:nrow(dados_analise)) {
    y_rep_i[j] <- rnorm(1, as.numeric(XB[j,1]), sqrt(as.numeric(sigma[i,1])))
  }
  y_rep[[i]] <- y_rep_i
}

stopCluster(cl)

#Salvar dados
dados <- do.call(rbind, y_rep)
dados <- as.data.frame(dados)
write_csv(dados, "y_rep")

##Diagnóstico do Modelo

#Selecionar 1000000 de linhas por restricoes computacionais
set.seed(1234)
linha <- sample(1:nrow(dados), 1000000, replace = TRUE)
coluna <- sample(1:ncol(dados), 1000000, replace = TRUE)

#Computar erro de predicao
dados2 <- as.matrix(dados)
residuos <- dados_analise$Media_Enem[coluna] - dados2[cbind(linha, coluna)]
df2 <- data.frame("predito" = dados2[cbind(linha, coluna)], "residuos" = residuos, "indice" = 1:1000000)

#Histograma dos residuos
ggplot(df2, aes(x = residuos))+ 
  geom_histogram(fill = "#1E90FF", color = "black")+
  labs(x = "Residuos", y = "Frequencia")+
  theme_bw()

#Boxplot dos residuos
ggplot(df2, aes(y = residuos))+ 
  geom_boxplot(fill = "#1E90FF", color = "black")+
  labs(y = "Residuos")+
  theme_bw() 

#Grafico Valores Preditos x Residuos
ggplot(df2, aes(x = predito, y = residuos))+ 
  geom_point(color = "#1E90FF", fill = "#1E90FF", alpha = 0.1)+ 
  labs(x = "Valores Preditos", y = "Residuos")+
  theme_bw()

#Grafico Sequencia x Residuos
ggplot(df2, aes(x = indice, y = residuos)) +
  geom_point(color = "#1E90FF", fill = "#1E90FF", alpha = 0.1)+ 
  labs(x = "Indice da Observacao", y = "Residuos") +
  theme_bw()

## Estatística T

library(furrr)
library(future)
dados_analise <- read_csv("Dados_ENEM_Limpos2023.csv")
yrep <- read_csv("y_rep.csv")

set.seed(1234)
residuos <- numeric(1000000)
linha <- sample(1:1289, 1000000, replace = TRUE)
coluna <- sample(1:265877, 1000000, replace = TRUE)

residuos <- dados_analise$Media_Enem[coluna] - as.matrix(yrep)[cbind(linha, coluna)]

#Paralelizar para reduzir tempo de processamento computacional
plan(multisession, workers = 6)
options(future.globals.maxSize = 4 * 1024^3) 
residuos <- future_map_dbl(1:1000000, ~{
  dados_analise$Media_Enem[coluna[.x]] - yrep[linha[.x], coluna[.x]]
})

for (i in 1:10000) {
  residuos[i] <- dados_analise$Media_Enem[coluna[i]] - yrep[linha[i], coluna[i]]
}

plot(dados_analise$Media_Enem[coluna], as.matrix(yrep)[cbind(linha, coluna)])

#Estatistica T
dados_teste <- read_csv("Dados_teste_me705.csv")

X <- model.matrix(lm(Media_Enem ~., dados_teste))
X <- X[,-c(5, 6, 12)]

T_ytheta <- function(y, beta, sigma2) {
  XB <- X%*%beta
  return(
    mean(
      (y - XB)^2/sigma2
    )
  )
}

T_dados <- numeric(nrow(sigma_atualizados))
y <- as.matrix(dados_teste$Media_Enem)

for (i in 1:nrow(sigma_atualizados)) {
  T_dados[i] <- T_ytheta(
    y, as.matrix(t(betas_atualizados[i,])), as.numeric(sigma_atualizados[i,1])
  )
}

T_yrep <- numeric(nrow(sigma_atualizados))

for (i in 1:nrow(sigma_atualizados)) {
  T_dados[i] <- T_ytheta(
    as.matrix(t(yrep[i,])), as.matrix(t(betas_atualizados[i,])), as.numeric(sigma_atualizados[i,1])
  )
}
T_yrep <- t_yrep
mean(T_yrep < T_dados)

## Conclusão

dados_analise <- read_csv("Dados_ENEM_Limpos2023.csv")
yrep <- read_csv("y_rep.csv")

set.seed(1234)
residuos <- numeric(1000000)
linha <- sample(1:1289, 1000000, replace = TRUE)
coluna <- sample(1:265877, 1000000, replace = TRUE)

yrep_sorteados <- data.frame("Amostras" = as.matrix(yrep)[cbind(linha, coluna)])
yrep_sorteados %>% ggplot() +
  geom_density(aes(x = Amostras), color = "blue", fill = "#1E90FF") +
  labs(x = "Nota Media do ENEM", y = "Densidade") +
  theme_bw()

sapply(betas_atualizados, mean)
mean(sigma_atualizados$V1)

data.frame("Parametro" = paste0("Beta", c(0,1,2,3,6,7,8,9)),
           "Estimativa" = sapply(betas_atualizados, mean)[1:8],
           "Parametro" = c(paste0("Beta", c(10,12,13,14,15,16,17)), "Sigma2"),
           "Estimativa" = c(sapply(betas_atualizados, mean)[9:15], mean(sigma_atualizados$V1)))
xtable::xtable(data.frame("Parametro" = paste0("Beta", c(0,1,2,3,6,7,8,9)),
                          "Estimativa" = sapply(betas_atualizados, mean)[1:8],
                          "Parametro" = c(paste0("Beta", c(10,12,13,14,15,16,17)), "Sigma2"),
                          "Estimativa" = c(sapply(betas_atualizados, mean)[9:15], mean(sigma_atualizados$V1))))

dados_analise %>% ggplot() +
  geom_histogram(aes(x = Media_Enem)) +
  geom_density(aes(x = Media_Enem), color = "blue") +
  labs(x = "Nota Media do ENEM", y = "Densidade") +
  theme_bw()
dados_analise %>% 
  ggplot(aes(x = Media_Enem)) +
  geom_histogram(aes(y = ..count..),
                 fill = "#1E90FF", color = "black") +
  labs(x = "Nota Media do ENEM", y = "Frequencia") +
  theme_bw()