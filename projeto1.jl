# Implementação do Projeto da disciplina de SME0104 -- Cálculo Numérico
#
# Projeto 1: Sistema mecânico
#
# = Integrantes
# | Nome | NUSP |
# | Lucas Rodrigues Baptista | 15577631 |
# | Nicholas Eiti Dan        | 14600749 |
# | Otávio Biagioni Melo     | 15482604 |


# %% Funções auxiliares
"""
    relErr(x, y)

Calcula o erro relativo de `x` com relação à `y`.
"""
function relErr(x :: T, y :: T) :: AbstractFloat where T <: Real
    return float((abs(y - x)/max(abs(y), one(T))))
end

"""
    mpf(x_0, f, ϕ)

Executa o método do ponto fixo sobre `ϕ` (obtido de `f`) com chute inicial `x_0`.

> Obs. `f` é argumento apenas para checar o resíduo do resultado
> obtido da iteração

"""
function mpf(x_0 :: T,
             f :: Function,       # f :: T -> T
             ϕ :: Function,     # phi :: T -> T
             maxIter :: Integer = 1000,
             res :: Real = 1e-8,
             ϵRel :: Real = 1e-6) :: T where T <: Real
    old_x :: T = x_0
    x :: T = x_0

    for _ in 1:maxIter
        old_x = x
        x = ϕ(x)

        if ϵRel >= relErr(old_x, x) && res >= abs(f(x))
            break
        end
    end

    return x
end

# Comprimentos das barras e constantes (Talvez coloque isso como
# argumento, não sei)
const l1, l2, l3, l4 = 10, 13, 8, 10
const r1 = l1/l2
const r2 = l1/l4
const r3 = (l1^2 + l2^2 - l3^2 + l4^2)/(2*l2*l4)

"""
Função gerada da **equação de Freudenstein**
```math
    -\\dfrac{l_1}{l_4} ⋅ cos(α) + \\dfrac{l_1}{l_4} ⋅ cos(β) - cos(β - α) = - \\dfrac{l_1^2 + l_2^2 - l_3^2 + l_4^2}{2 l_2 l_4},
```
onde ``l_i`` é o comprimento da ``i``-ézima barra, ``β`` é o ângulo de entrada
e ``α`` é o ângulo de saída.

> Obs. A função está na forma curry, para podermos aplicar o MPF sobre
> f(β) (que é uma função).

Definimos a função ``f(β)`` de maneira que ``[f(β)](x) = 0`` se e somente se
``x`` e ``β`` satisfazem a equação de Freudenstein (substituindo ``α`` por ``x``).
"""
f = β -> x -> r1*cos(β) - r2*cos(x) - cos(β - x) + r3

"Derivada de f."
df = β -> x -> r2*sin(x) - sin(β - x)

"Derivada segunda de f."
ddf = β -> x -> r2*cos(x) + cos(β - x)

"Função tal que ``[f(β)](x) = 0 ⟺  [ϕ(β)](x) = x``."
ϕ = β -> x -> x - f(β)(x)/df(β)(x)
"Derivada (sobre x) de `ϕ`"
dϕ = β -> x -> - (ddf(β)(x) * f(β)(x))/(df(β)(x)^2)

"""
    αIsolated(x_0, β)

Calcula `α` (ângulo de saída), dado um chute inicial `x_0` com
ângulo de entrada `β`.

> Obs. Neste caso, estamos ignorando a interpretação física,
> esquecendo valores como a gravidade e o momento das barras.

"""
αIsolated = x_0 -> β -> mpf(x_0, f(β), ϕ(β))
