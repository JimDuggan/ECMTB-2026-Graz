C = matrix(c(10,100,300,400),nrow = 2,byrow =T)

N <- c(5, 10)

m_row = sweep(C,1,STATS=N,FUN="/")

m_col = sweep(C,2,STATS=N,FUN="/")

