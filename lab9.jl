const r12 = 1.0    
const r32 = 3.0    
const r24 = 1.0    
const r34 = 1.0   
const r13 = 0.875 
const ξ   = 9.0    

function create_matrix()
    A = zeros(4, 4)

    A[1, :] = [0, 0, 0, 1]

    A[2, :] = [1, 0, 0, 0]

    A[3, :] = [1/r12, -(1/r12 + 1/r32 + 1/r24), 1/r32, 1/r24]

    A[4, :] = [1/r13, 1/r32, -(1/r13 + 1/r32 + 1/r34), 1/r34]

    return A
end

b = [0, ξ, 0, 0]

A = create_matrix()
φ = A \ b  

println("Матрица системы A:")
display(A)
println("\n")

println("Вектор правой части b:")
println(b)
println("\n")

println("Решение (потенциалы φ):")
println("φ[1] = $(φ[1])")
println("φ[2] = $(φ[2])")
println("φ[3] = $(φ[3])")
println("φ[4] = $(φ[4])")

I12 = (φ[1] - φ[2]) / r12
I13 = (φ[1] - φ[3]) / r13
I32 = (φ[3] - φ[2]) / r32
I24 = (φ[2] - φ[4]) / r24
I34 = (φ[3] - φ[4]) / r34

println("\nТоки:")
println("I12 = (φ1 - φ2)/r12 = $I12 A")
println("I13 = (φ1 - φ3)/r13 = $I13 A")
println("I32 = (φ3 - φ2)/r32 = $I32 A")
println("I24 = (φ2 - φ4)/r24 = $I24 A")
println("I34 = (φ3 - φ4)/r34 = $I34 A")
