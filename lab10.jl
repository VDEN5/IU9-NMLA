function forward_substitution(L, b)
    n = length(b)
    y = zeros(Float64, n)

    #y_1 = b_1
    y[1] = b[1]

    #y_i = b_i - sum_{s=1}^{i-1} l_is * y_s
    for i in 2:n
        s = 0.0
        for t in 1:i-1
            s += L[i, t] * y[t]
        end
        y[i] = b[i] - s
    end
    return y
end

function back_substitution(U, y)
    n = length(y)
    x = zeros(Float64, n)

    #x_n = y_n / u_nn
    x[n] = y[n] / U[n, n]

    #x_i = (y_i - sum_{s=i+1}^{n} u_is * x_s) / u_ii
    for i in n-1:-1:1
        s = 0.0
        for t in i+1:n
            s += U[i, t] * x[t]
        end
        x[i] = (y[i] - s) / U[i, i]
    end
    return x
end

function lu_solve(A, b)
    L, U = lu_decompose(A)          
    y = forward_substitution(L, b) 
    x = back_substitution(U, y)     
    return x
end

A = [2.0 1.0 1.0;
     4.0 3.0 3.0;
     8.0 7.0 9.0]

b = [4.0, 10.0, 24.0]

x = lu_solve(A, b)
println("x = ", x)
println("Проверка A*x = ", A * x)

