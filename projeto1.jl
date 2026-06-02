# Implementação do Projeto da disciplina de SME0104 - Cálculo Numérico
#
# Projeto 1: Sistema mecânico
#
# Integrantes:
# | Nome | NUSP |
# | Lucas Rodrigues Baptista | 15577631 |
# | Nicholas Eiti Dan        | 14600749 |
# | Otávio Biagioni Melo     | 15482604 |

using Plots

# === Comprimentos das barras e constantes ===
const l1, l2, l3, l4 = 10.0, 13.0, 8.0, 10.0
const c1 = l1 / l2
const c2 = l1 / l4
const c3 = (l1^2 + l2^2 - l3^2 + l4^2) / (2 * l2 * l4)

# === Funções Auxiliares ===
function freudenstein(alpha, beta)
    return c1 * cos(beta) - c2 * cos(alpha) - cos(beta - alpha) + c3
end

function derivada_freudenstein(alpha, beta)
    return c2 * sin(alpha) - sin(beta - alpha)
end

function calcular_erro_relativo(atual, novo)
    return abs(novo - atual) / max(abs(novo), 1.0)
end

# === Método de Newton-Raphson ===
function newton_raphson(chute_inicial_alpha, beta; tolerancia=1e-6, max_iter=100)
    alpha = chute_inicial_alpha
    
    for iteracao in 1:max_iter
        f_val = freudenstein(alpha, beta)
        df_val = derivada_freudenstein(alpha, beta)
        
        # Evita divisão por zero
        if abs(df_val) < 1e-12 
            return NaN
        end
        
        # Passo de Newton-Raphson: x_{k+1} = x_k - f(x_k)/f'(x_k)
        novo_alpha = alpha - (f_val / df_val)
        
        if !isfinite(novo_alpha)
            return NaN
        end
        
        # Critério de parada
        if calcular_erro_relativo(alpha, novo_alpha) <= tolerancia && abs(f_val) <= tolerancia
            return novo_alpha
        end
        
        alpha = novo_alpha
    end
    
    return NaN # Caso estore limite de iterações
end

# === Resolução e Gráficos (Item 2a) ===
valores_beta_2a = range(0, 5*π/6, length=60)
raizes_ramo1 = [newton_raphson(-0.1, beta) for beta in valores_beta_2a]
raizes_ramo2 = [newton_raphson(2*π/3, beta) for beta in valores_beta_2a]

grafico_2a = plot(valores_beta_2a, raizes_ramo1, label="Chute x₀ = -0.1", lw=2, color=:blue)
plot!(grafico_2a, valores_beta_2a, raizes_ramo2, label="Chute x₀ = 2π/3", lw=2, color=:red, linestyle=:dash)

xlabel!("Ângulo de Entrada β (rad)")
ylabel!("Ângulo de Saída α (rad)")
title!("Raízes via Newton-Raphson")
savefig("item2a.png")

# === Análise de Descontinuidades (Item 2b) ===
valores_beta_total = range(0, 2*π, length=100)
raizes_completas_1 = [newton_raphson(-0.1, beta) for beta in valores_beta_total]
raizes_completas_2 = [newton_raphson(2*π/3, beta) for beta in valores_beta_total]

grafico_2b = plot(valores_beta_total, raizes_completas_1, label="Chute x₀ = -0.1", lw=2, color=:blue)
plot!(grafico_2b, valores_beta_total, raizes_completas_2, label="Chute x₀ = 2π/3", lw=2, color=:red, linestyle=:dash)

xlabel!("Ângulo de Entrada β (rad)")
ylabel!("Ângulo de Saída α (rad)")
title!("Descontinuidades do Mecanismo (Não-Grashof)")
savefig("item2b.png")

# === Simulação com Animação (Item 3) ===
animacao = @animate for i in 1:length(valores_beta_total)
    beta_atual = valores_beta_total[i]
    alpha_atual = raizes_completas_2[i] # Simulando o Ramo 2
    
    # Articulações fixas
    x_p1, y_p1 = 0.0, 0.0
    x_p4, y_p4 = l1, 0.0
    
    # Extremidade da barra motriz
    x_p3, y_p3 = l1 + l4 * cos(beta_atual), l4 * sin(beta_atual)
    
    # Verifica se existe uma configuração geométrica válida
    distancia_p1_p3 = hypot(x_p3, y_p3)
    mecanismo_fecha = abs(l2 - l3) <= distancia_p1_p3 <= (l2 + l3)

    # Detecta saltos entre ramos da solução numérica
    salto_numerico = i > 1 && abs(alpha_atual - raizes_completas_2[i-1]) > 0.5
    
    p = plot([x_p1, x_p4], [y_p1, y_p4], color=:black, lw=2, linestyle=:dash,
             xlims=(-5, 21), ylims=(-15, 15), size=(700,700), aspect_ratio=:equal, legend=false,
             title="Mecanismo (β = $(round(beta_atual, digits=2)) rad)")
    plot!(p, [x_p4, x_p3], [y_p4, y_p3], marker=:circle, lw=4, color=:purple)
    plot!(p, [x_p1], [y_p1], marker=:circle, color=:purple) 
    
    # Desenha o mecanismo apenas para soluções válidas
    if mecanismo_fecha && !salto_numerico && !isnan(alpha_atual)
        x_p2, y_p2 = l2 * cos(alpha_atual), l2 * sin(alpha_atual)
        plot!(p, [x_p1, x_p2, x_p3], [y_p1, y_p2, y_p3], marker=:circle, lw=4, color=:purple)
    end
end

gif(animacao, "item3.gif", fps=15)