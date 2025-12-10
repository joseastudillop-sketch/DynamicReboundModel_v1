using DifferentialEquations
using PlotlyJS

# --- 1. Definición de Parámetros del Modelo ---
println("Definiendo Parámetros del Modelo...")

p1 = ( # Usando NamedTuple para parámetros
    # Parámetros Base del Sistema
    S_base = 100.0,        # Demanda base de servicio útil (unidades de demanda/mes)
    epsilon_0 = 1.0,       # Eficiencia inicial (adimensional, normalizada)
    P_E_base = 1,          # Precio base de la energía (p.u./unidad de energía)

    # Parámetros de la Mejora de Eficiencia
    M_IE = 0.05,           # Magnitud de la mejora de eficiencia 
    t_IE = 2.0,            # Tiempo de activación de la mejora de eficiencia (mes)

    # Parámetros del Efecto Rebote Directo
    eta_epsilon_S = 1.5,   # Elasticidad eficiencia del servicio S 
    tau_D = 2.0,           # Tiempo de retardo característico para el DRE (meses)
    N_delay = 3,           # Orden del retardo de Erlang (debe ser >= 1)

    # Parámetros de la Política Fiscal (Impuesto)
    P_T = 0,               # Magnitud del impuesto (10% fraccional sobre el precio base)
     #P_T = 0.215 (Iguala consumo de energia anual)  
    t_T = 6,               # Tiempo de activación del impuesto (mes)
    
    # Elasticidades
    eta_P = -0.5,          # Elasticidad precio de la demanda de servicio S
    eta_S_CMS = 0,         # Elasticidad de S respecto a CMS (positiva)

    # Parámetros para Ahorro Monetario Acumulado (CMS)
    # Presupuesto de Energía Base: Gasto energético inicial
    EnergyBudget_base = 1 * (100.0 / 1.0)# (P_E_base * (S_base / epsilon_0)) (p.u./mes)
)


# --- 2. Definición del Sistema de Ecuaciones Diferenciales ---
println("Definiendo el sistema de EDOs...")

function energy_rebound_model_unconstrained_budget!(du, u, p_nt, t) 
    # Extraer parámetros (igual que antes)
    S_base, epsilon_0, P_E_base = p_nt.S_base, p_nt.epsilon_0, p_nt.P_E_base
    M_IE, t_IE = p_nt.M_IE, p_nt.t_IE
    eta_epsilon_S, tau_D, N_delay = p_nt.eta_epsilon_S, p_nt.tau_D, Int(p_nt.N_delay)
    P_T, t_T = p_nt.P_T, p_nt.t_T
    eta_P = p_nt.eta_P
    eta_S_CMS = p_nt.eta_S_CMS # Asumimos que este feedback AÚN se aplica
    EnergyBudget_base = p_nt.EnergyBudget_base

    # Extraer los estados del vector u
    L = u[1:N_delay]
    CMS = u[N_delay + 1]

    # --- Variables Exógenas y Algebraicas ---
    I_E_t = M_IE * (t >= t_IE ? 1.0 : 0.0)                            # Mejora de eficiencia activada
    epsilon_t_val = epsilon_0 + I_E_t                                 # Eficiencia en tiempo t
    X_DRE_t = eta_epsilon_S * I_E_t                                   # Impulso al DRE en tiempo t
    DRE_V_t = L[N_delay]                                              # Valor actual del DRE(t)
    Tax_val_t = P_T * (t >= t_T ? 1.0 : 0.0)                          # Impuesto activado
    E_P_t = P_E_base * (1 + Tax_val_t)                                # Precio de la energía con impuesto
    Tax_eff_t = (DRE_V_t > 0 && Tax_val_t > 0) ? Tax_val_t : 0.0      # Efecto del impuesto solo si hay rebote positivo

    # --- Cálculo de S(t) (incluyendo feedback de CMS si eta_S_CMS != 0) ---
    S_rebound_primary_t = S_base * (1 + DRE_V_t)
    S_affected_by_policy_t = S_rebound_primary_t * (1 + eta_P * Tax_eff_t)
    S_affected_by_policy_t = max(0.0, S_affected_by_policy_t)

    # El feedback de CMS a S sigue activo, pero CMS ahora puede ser negativo.
    # Si quieres que solo CMS positivo afecte S, mantén max(0.0, CMS).
    # Si quieres que la deuda (CMS negativo) también afecte S (ej. reduciéndolo),
    # entonces usa CMS directamente (y ajusta la lógica de cms_effect_factor).
    # Por ahora, mantendré max(0.0, CMS) para el factor de estímulo.
    #cms_for_S_feedback = max(0.0, CMS) 
    cms_for_S_feedback = CMS
    cms_effect_factor = 0.0
    if EnergyBudget_base != 0.0
        cms_effect_factor = eta_S_CMS * (cms_for_S_feedback / EnergyBudget_base)
    end
    S_actual_t = S_affected_by_policy_t * (1 + cms_effect_factor) # S_desired_t es ahora S_actual_t
    S_actual_t = max(0.0, S_actual_t)

    

    # --- Calcular Consumo y Gasto Energético ---
    # Ya no hay distinción entre "deseado" y "actual" para E_Exp por límite de CMS
    F_EC_actual_t = (epsilon_t_val > 0 ? S_actual_t / epsilon_t_val : 0.0)
    F_EC_actual_t = max(0.0, F_EC_actual_t)
    E_Exp_actual_t = E_P_t * F_EC_actual_t
    
    # --- Derivadas de los Estados (du) ---
    # ... (dL para retardo Erlang como antes) ...
    dL = zeros(N_delay) 
    if N_delay > 0 
        if tau_D > 0
            flow_rate_factor = N_delay / tau_D
            dL[1] = flow_rate_factor * (X_DRE_t - L[1])
            for i in 2:N_delay
                dL[i] = flow_rate_factor * (L[i-1] - L[i])
            end
        else 
            dL[1] = (X_DRE_t - L[1]) * 1e9 
            for i in 2:N_delay
                dL[i] = (L[i-1] - L[i]) * 1e9
            end
        end
        for i in 1:N_delay
            du[i] = dL[i]
        end
    end
    
    # Derivada para Cumulative Monetary Savings (CMS(t)) SIN RESTRICCIÓN DE PISO
    dCMS_dt = EnergyBudget_base - E_Exp_actual_t 
    du[N_delay + 1] = dCMS_dt
    
    return nothing 
end

# --- IMPORTANTE: Al llamar a ODEProblem ---
# prob = ODEProblem(energy_rebound_model_unconstrained_budget!, u0, tspan, p)

# --- El bucle de post-procesamiento para gráficos también se simplifica ---
# Ya no necesita la lógica if para E_Exp_actual_t_plot, S_actual_t_plot, F_EC_actual_t_plot
# porque se calculan directamente en la función del modelo.
# Simplemente replicarías los cálculos de S_actual_t, F_EC_actual_t, E_Exp_actual_t
# como están ahora en energy_rebound_model_unconstrained_budget!
# --- 3. Definición de Condiciones Iniciales y Rango de Tiempo ---
println("Definiendo condiciones iniciales y rango de tiempo...")

if p1.N_delay < 1 
    error("N_delay (orden del retardo de Erlang) debe ser al menos 1 para esta implementación con retardo Erlang.")
end
u0 = zeros(p1.N_delay + 1) # [L1_0, ..., LN_0, CMS_0]

tspan = (0.0, 12.0) 
simulation_times = range(tspan[1], tspan[2], step=0.01) # Paso más pequeño

# --- 4. Configuración y Solución del Problema de EDO ---
println("Configurando y resolviendo el problema de EDO...")
prob = ODEProblem(energy_rebound_model_unconstrained_budget!, u0, tspan, p1)
sol = solve(prob, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=simulation_times)
println("Simulación completada.")

# --- 5. Recálculo de Variables Algebraicas y Visualización ---
println("Calculando variables para graficar y graficando...")
function SolSDARE(sol_ode, px)
    # Extraer estados de la solución
    L_states_sol = sol_ode[1:px.N_delay, :]
    CMS_series_val = sol_ode[px.N_delay+1, :] 
    DRE_V_series_val = L_states_sol[px.N_delay, :]

    # Inicializar series
    S_actual_series_val = zeros(length(sol_ode.t))
    F_EC_actual_series_val = zeros(length(sol_ode.t))
    E_Exp_actual_series_val = zeros(length(sol_ode.t))
    U_CUW_series_val = zeros(length(sol_ode.t))
    E_P_series_val = zeros(length(sol_ode.t))
    epsilon_t_series_val = zeros(length(sol_ode.t))
    X_DRE_series_val = zeros(length(sol_ode.t))

    # Bucle para recalcular variables algebraicas CONSISTENTEMENTE con la lógica del modelo
    for i in 1:length(sol_ode.t)
        current_t = sol_ode.t[i]
        # Estados del solver para este punto de tiempo
        current_L_states = sol_ode.u[i][1:px.N_delay]
        current_CMS = sol_ode.u[i][px.N_delay+1]
        current_DRE_V_t = current_L_states[px.N_delay]
        
        # Replicar cálculos algebraicos tal como en la función del modelo
        _I_E_t = px.M_IE * (current_t >= px.t_IE ? 1.0 : 0.0)
        _epsilon_t_val = px.epsilon_0 + _I_E_t
        _X_DRE_t = px.eta_epsilon_S * _I_E_t 
        
        _Tax_val_t = px.P_T * (current_t >= px.t_T ? 1.0 : 0.0)
        _Tax_eff_t = (current_DRE_V_t > 0 && _Tax_val_t > 0) ? _Tax_val_t : 0.0
        _E_P_t = px.P_E_base * (1 + _Tax_val_t)
        
        _S_rebound_primary_t = px.S_base * (1 + current_DRE_V_t)
        _S_affected_by_policy_t = _S_rebound_primary_t * (1 + px.eta_P * _Tax_eff_t)
        _S_affected_by_policy_t = max(0.0, _S_affected_by_policy_t)

        #_cms_for_S_feedback = max(0.0, current_CMS) 
        _cms_for_S_feedback = current_CMS
        _cms_effect_factor = 0.0
        if px.EnergyBudget_base != 0.0
            _cms_effect_factor = px.eta_S_CMS * (_cms_for_S_feedback / px.EnergyBudget_base)
        end
        _S_desired_t = _S_affected_by_policy_t * (1 + _cms_effect_factor)
        _S_desired_t = max(0.0, _S_desired_t)



        _F_EC_desired_t = (_epsilon_t_val > 0 ? _S_desired_t / _epsilon_t_val : 0.0)
        _E_Exp_desired_t = _E_P_t * _F_EC_desired_t

        _E_Exp_actual_t_plot = _E_Exp_desired_t
        _S_actual_t_plot = _S_desired_t
        _F_EC_actual_t_plot = _F_EC_desired_t

        # if current_CMS <= 1e-6 && _E_Exp_desired_t > p.EnergyBudget_base
        #     _E_Exp_actual_t_plot = p.EnergyBudget_base
        #     if _E_P_t > 1e-9
        #         _F_EC_actual_t_plot = _E_Exp_actual_t_plot / _E_P_t
        #         _S_actual_t_plot = _F_EC_actual_t_plot * _epsilon_t_val
        #     else
        #         _F_EC_actual_t_plot = 0.0
        #         _S_actual_t_plot = 0.0
        #     end
        #     _S_actual_t_plot = max(0.0, _S_actual_t_plot)
        #     _F_EC_actual_t_plot = max(0.0, _F_EC_actual_t_plot)
        # end
        
        _U_CUW_t = (_S_actual_t_plot > 0 ? _E_Exp_actual_t_plot / _S_actual_t_plot : NaN)

        # Guardar valores
        S_actual_series_val[i] = _S_actual_t_plot
        F_EC_actual_series_val[i] = _F_EC_actual_t_plot
        E_Exp_actual_series_val[i] = _E_Exp_actual_t_plot
        U_CUW_series_val[i] = _U_CUW_t
        E_P_series_val[i] = _E_P_t
        epsilon_t_series_val[i] = _epsilon_t_val
        X_DRE_series_val[i] = _X_DRE_t 
    end
    return  S_actual_series_val, F_EC_actual_series_val, 
    E_Exp_actual_series_val, U_CUW_series_val, 
    E_P_series_val, epsilon_t_series_val,
    X_DRE_series_val, DRE_V_series_val, CMS_series_val
end

S_actual_series_val, F_EC_actual_series_val, E_Exp_actual_series_val,U_CUW_series_val, E_P_series_val, epsilon_t_series_val,X_DRE_series_val, DRE_V_series_val, CMS_series_val = SolSDARE(sol, p1)


#Grafico
# 1. Definir las trazas (cada una como PlotlyJS.scatter)
tr_epsilon = PlotlyJS.scatter(
    x = sol.t,
    y = epsilon_t_series_val,
    mode = "lines",
    name = "Efficiency",
    line = attr(width=3, palette=:batlowW50),
    color_palette =:"grays",
    fill = "tozeroy",
    fillcolor = "grays",
    showlegend = true
)


tr_DRE = PlotlyJS.scatter(
    x = sol.t,
    y = DRE_V_series_val,
    mode = "lines",
    name = "Direct Rebound Effect",
    line = attr(width=3),
    color_palette =:"oslo50",
    fill = "tozeroy",
    fillcolor = "oslo50",
    showlegend = true
)


tr_S = PlotlyJS.scatter(
    x = sol.t,
    y = S_actual_series_val,
    mode = "lines",
    name = "Useful Work Demand",
    line = attr(color="purple", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(50,0,50,0.3)",
    showlegend = true
)


tr_FEC = PlotlyJS.scatter(
    x = sol.t,
    y = F_EC_actual_series_val,
    mode = "lines",
    name = "Energy Consumption",
    showlegend = true
)


tr_Exp = PlotlyJS.scatter(
    x = sol.t,
    y = E_Exp_actual_series_val,
    mode = "lines",
    name = "Energy Expenditure",
    showlegend = true
)


tr_UCUW = PlotlyJS.scatter(
    x = sol.t,
    y = U_CUW_series_val,
    mode = "lines",
    name = "Unitary Cost of UW",
    showlegend = true
)

#=
tr_CMS = PlotlyJS.scatter(
    x = sol.t,
    y = CMS_series_val,
    mode = "lines",
    name = "Cumulative Monetary Savings",
    line = attr(color="magenta", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(255,0,255,0.3)"
)
=#


# Tras haber calculado ‘epsilon_t_series_val’:
y1_min = minimum(epsilon_t_series_val)
y1_max = maximum(epsilon_t_series_val)
y2_min = minimum(DRE_V_series_val)
y2_max = maximum(DRE_V_series_val)
y3_min = minimum(S_actual_series_val)
y3_max = maximum(S_actual_series_val)
y4_min = minimum(F_EC_actual_series_val)
y4_max = maximum(F_EC_actual_series_val)
y5_min = minimum(E_Exp_actual_series_val)
y5_max = maximum(E_Exp_actual_series_val)
y6_min = minimum(U_CUW_series_val)
y6_max = maximum(U_CUW_series_val)
y7_min = minimum(CMS_series_val)
y7_max = maximum(CMS_series_val)


# Función para convertir color hex + opacidad → rgba string
function rgba(hex::String, alpha::Float64)
    r = parse(Int, hex[2:3], base=16)
    g = parse(Int, hex[4:5], base=16)
    b = parse(Int, hex[6:7], base=16)
    return "rgba($r,$g,$b,$alpha)"
end

# Estiliza una traza estilo stream con opacidad de relleno ajustable
function stylize_stream!(trace, color_hex::String, opacity::Float64=0.3)
    trace[:mode] = "lines"
    trace[:line] = attr(width=2, shape="spline", smoothing=0.6, color=color_hex)
    trace[:fill] = "tonexty"
    trace[:fillcolor] = rgba(color_hex, opacity)
    return trace
end


# Colores en escala de grises (hex y rgba equivalentes)
# color_hexes = [
#     "#1B1B1B",  # Negro casi puro (base oscura)
#     "#2C3E50",  # Azul grisáceo muy oscuro
#     "#34495E",  # Azul oscuro
#     "#3E6EB0",  # Azul medio
#     "#5C8DDE",  # Azul saturado
#     "#82A9E3",  # Azul claro
#     "#A9C1E6",  # Azul pálido
#     "#CCD9EC",  # Azul grisáceo muy claro
#     "#F2F2F2"   # Casi blanco
# ]

color_hexes = [
    "#3B0910",  # Rojo vino muy oscuro
    "#852618",  # Rojo ladrillo profundo
    "#B8461D",  # Rojo anaranjado fuerte
    "#DD6E2E",  # Naranja tostado
    "#F7943E",  # Naranja suave
    "#FDB464",  # Durazno brillante
    "#FFD796",  # Amarillo pálido cálido
    "#FFF0C4",  # Marfil anaranjado claro
    "#FFFFFF"   # Blanco
]

color_hexes2 = [
    "#0B3C49",  # 1. Verde petróleo muy oscuro
    "#145E5A",  # 2. Verde azulado profundo
    "#1F8074",  # 3. Verde esmeralda medio
    "#2CA788",  # 4. Verde jade
    "#3DC99A",  # 5. Turquesa saturado
    "#56C6AA",  # 6. Verde espuma de mar
    "#88DDC4",  # 7. Menta suave
    "#ADE8D5",  # 8. Verde agua claro
    "#CFF3E6",  # 9. Verde hielo pálido
    "#E4FBF1"   # 10. Turquesa casi blanco
]


opacity = 0.3

stylize_stream!(tr_epsilon, color_hexes[1], opacity)
stylize_stream!(tr_DRE,     color_hexes2[1], opacity)
stylize_stream!(tr_S,       color_hexes[1], opacity)
stylize_stream!(tr_FEC,     color_hexes2[1], opacity)
stylize_stream!(tr_Exp,     color_hexes[1], opacity)
stylize_stream!(tr_UCUW,    color_hexes2[1], opacity)
#stylize_stream!(tr_CMS,    color_hexes[1], opacity)

# 2. Rango dinámico para que las variaciones se noten
function expand_range(minval, maxval; factor=0.1)
    δ = maxval - minval
    if δ < 1e-3
        return [minval - 0.1, maxval + 0.1]
    end
    return [minval - δ * factor, maxval + δ * factor]
end

r1 = expand_range(y1_min, y1_max)
r2 = expand_range(y2_min, y2_max)
r3 = expand_range(y3_min, y3_max)
r4 = expand_range(y4_min, y4_max)
r5 = expand_range(y5_min, y5_max)
r6 = expand_range(y6_min, y6_max)
r7 = expand_range(y7_min, y7_max)

# 3. Asignación de ejes a cada traza
tr_epsilon["xaxis"] = "x1"; tr_epsilon["yaxis"] = "y1"
tr_DRE["xaxis"]     = "x1"; tr_DRE["yaxis"]     = "y2"
tr_S["xaxis"]       = "x2"; tr_S["yaxis"]       = "y3"
tr_FEC["xaxis"]     = "x2"; tr_FEC["yaxis"]     = "y4"
tr_Exp["xaxis"]     = "x3"; tr_Exp["yaxis"]     = "y5"
tr_UCUW["xaxis"]    = "x3"; tr_UCUW["yaxis"]    = "y6"
#tr_CMS["xaxis"]    =  "x4"; tr_CMS["yaxis"]    =  "y7"


for tr in [tr_epsilon, tr_DRE, tr_S, tr_FEC, tr_Exp, tr_UCUW]
    tr[:showlegend] = true
end

# etiquetas (a) (b) (c) solo una vez
annotations = [
    attr(
        text = "(a)", x = 0.5, y = 1.02,
        xref = "paper", yref = "paper",
        showarrow = false,
        font = attr(size = 12, color = "black")
    ),
    attr(
        text = "(b)", x = 0.5, y = 0.77,
        xref = "paper", yref = "paper",
        showarrow = false,
        font = attr(size = 12, color = "black")
    ),
    attr(
        text = "(c)", x = 0.5, y = 0.50,
        xref = "paper", yref = "paper",
        showarrow = false,
        font = attr(size = 12, color = "black")
    )
]

# 4. Layout final con ejes duales por subplot
lyt = Layout(
    grid = attr(rows=3, columns=1, pattern="independent"),
    showlegend = true,
    height = 650,
    width = 800,
    font = attr(size=10),
    paper_bgcolor = "white",
    plot_bgcolor = "white",
    legend = attr(
        orientation = "h",
        x = 0.5, y = 0.02,
        xanchor = "center", yanchor = "top",
        font = attr(size=10), bgcolor = "rgba(255,255,255,0)",
        borderwidth = 0,
        itemwidth = 120,           # Espacio horizontal reservado por item
        tracegroupgap = 10         # Espacio vertical entre grupos
    ),
    margin = attr(l=60, r=40, t=40, b=80),

    xaxis3 = attr(
        domain = [0.0, 1.0],
        anchor = "y5",
        title = "Time (months)",
        showticklabels = true,
        showgrid  = true,
        gridcolor = "lightgray",
        gridwidth = 1,
        zeroline  = false,
        showline  = true,
        linecolor = "black",
        linewidth = 1,
        tickcolor = "black",
        automargin = true,
        titlefont = attr(size=10)
    ),

    # Ejes Y (izquierda y derecha por fila)
    yaxis1 = attr(domain = [0.77, 1.0], 
        title = "Efficiency", 
        range = [0.95, 1.1], 
        side = "left", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black", 
        titlefont = attr(size=10),
        automargin = true),
    
    yaxis2 = attr(domain = [0.77, 1.0], 
        overlaying = "y1", 
        side = "right", 
        title = "Rebound", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        titlefont = attr(size=10), 
        range = [0, 0.08]),

    yaxis3 = attr(domain = [0.52, 0.75], 
        title = "Useful Work", 
        showgrid = false,
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        automargin = true,
        titlefont = attr(size=10),
        range = [92,110], 
        side = "left"),
    
    yaxis4 = attr(domain = [0.52, 0.75], 
        overlaying = "y3",
        side = "right", 
        title = "Energy Use",
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        titlefont = attr(size=10),
        automargin = true, 
        range = [89,110]),

    yaxis5 = attr(domain = [0.27, 0.50], 
    title = "Energy Expenditure", 
    showgrid = false,
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        automargin = true,
        titlefont = attr(size=10),
        range = r5, 
        side = "left"),

    yaxis6 = attr(domain = [0.27, 0.50], 
    overlaying = "y5", 
    side = "right", 
    title = "Unitary Cost",
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        automargin = true, 
        titlefont = attr(size=10), 
        range = r6),

  annotations = annotations        

)
#=
annotations = [
    attr(
        text = "(a)", x = 0.5, y = 1.02,
        xref = "paper", yref = "paper",
        showarrow = false,
        font = attr(size = 12, color = "black")
    ),
    attr(
        text = "(b)", x = 0.5, y = 0.77,
        xref = "paper", yref = "paper",
        showarrow = false,
        font = attr(size = 12, color = "black")
    ),
    attr(
        text = "(c)", x = 0.5, y = 0.5,
        xref = "paper", yref = "paper",
        showarrow = false,
        font = attr(size = 12, color = "black")
    )
]

lyt[:annotations] = annotations
=#

# 5. Crear figura
fig = Plot(
    [tr_epsilon,    # Efficiency
     tr_S,          # Useful Work Demand
     tr_Exp,        # Energy Expenditure
     tr_DRE,        # Direct Rebound Effect
     tr_FEC,        # Energy Consumption
     tr_UCUW],      # Unitary Cost of UW
    lyt
)
display(fig)
savefig(fig, "streamgraph_dual_axes.pdf"; width=900, height=700)
savefig(fig, "streamgraph_dual_axes.png"; width=900, height=700)

function area_under_curve(times::AbstractVector, vals::AbstractVector)
    @assert length(times) == length(vals) "Los vectores deben tener igual longitud."
    area = 0.0
    for i in 1:(length(times) - 1)
        Δt        = times[i+1] - times[i]
        promedioV = (vals[i] + vals[i+1]) / 2
        area += promedioV * Δt
    end
    return area
end

times = sol.t                     # Vector de tiempos de longitud N
Econs = F_EC_actual_series_val    # Vector de consumos E(t_i) de longitud N
area_energia = area_under_curve(times, Econs)
println("Área aproximada bajo la curva de consumo de energía: ",
        round(area_energia, digits=2), " [p.u·mes]")


    
## Scenario 1 vs. Scenario 3 (Figure 8)


ps3 = ( # Usando NamedTuple para parámetros
    # Parámetros Base del Sistema
    S_base = 100.0,        # Demanda base de servicio útil (unidades de demanda/mes)
    epsilon_0 = 1.0,       # Eficiencia inicial (adimensional, normalizada)
    P_E_base = 1,          # Precio base de la energía (p.u./unidad de energía)

    # Parámetros de la Mejora de Eficiencia
    M_IE = 0.05,           # Magnitud de la mejora de eficiencia (20%)
    t_IE = 2.0,            # Tiempo de activación de la mejora de eficiencia (mes)

    # Parámetros del Efecto Rebote Directo
    eta_epsilon_S = 1.5,   # Elasticidad eficiencia del servicio S (ej. rebote del 30%)
    tau_D = 1.0,           # Tiempo de retardo característico para el DRE (meses)
    N_delay = 2,           # Orden del retardo de Erlang (debe ser >= 1)

    # Parámetros de la Política Fiscal (Impuesto)
    P_T = 0, #P_T = 0.215 (Iguala consumo de energia anual)            # Magnitud del impuesto (10% fraccional sobre el precio base)
    t_T = 6,            # Tiempo de activación del impuesto (mes)
    
    # Elasticidades
    eta_P = -0.2,          # Elasticidad precio de la demanda de servicio S
    eta_S_CMS = 0.8,         # Elasticidad de S respecto a CMS (positiva)

    # Parámetros para Ahorro Monetario Acumulado (CMS)
    # Presupuesto de Energía Base: Gasto energético inicial
    EnergyBudget_base = 1 * (100.0 / 1.0)# (P_E_base * (S_base / epsilon_0)) (p.u./mes)
)

# --- 3. Definición de Condiciones Iniciales y Rango de Tiempo ---
println("Definiendo condiciones iniciales y rango de tiempo...")

if ps3.N_delay < 1 
    error("N_delay (orden del retardo de Erlang) debe ser al menos 1 para esta implementación con retardo Erlang.")
end
u0 = zeros(ps3.N_delay + 1) # [L1_0, ..., LN_0, CMS_0]

tspan = (0.0, 12.0) 
simulation_times = range(tspan[1], tspan[2], step=0.01) # Paso más pequeño

# --- 4. Configuración y Solución del Problema de EDO ---
println("Configurando y resolviendo el problema de EDO...")
probS6 = ODEProblem(energy_rebound_model_unconstrained_budget!, u0, tspan, ps3)
solS6 = solve(probS6, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=simulation_times)
println("Simulación completada.")

#S_actual_series_valS6, F_EC_actual_series_valS6, E_Exp_actual_series_valS6, E_P_series_valS6, epsilon_t_series_valS6,X_DRE_series_valS6 = SolSDARE(solS6)
S_actual_series_valS6, F_EC_actual_series_valS6, E_Exp_actual_series_valS6, U_CUW_series_valS6, E_P_series_valS6, epsilon_t_series_valS6, X_DRE_series_valS6, DRE_V_series_valS6, CMS_series_valS6 = SolSDARE(solS6, ps3)

tr_SS2 = PlotlyJS.scatter(
    x = sol.t,
    y = S_actual_series_val,
    mode = "lines",
    name = "Scenario 1 - Rebound Effect Open Loop",
    line = attr(color="purple", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(50,0,50,0.3)",
    showlegend = true
)

tr_SS6 = PlotlyJS.scatter(
    x = solS6.t,
    y = S_actual_series_valS6,
    mode = "dash",
    name = "Scenario 3 - Rebound Effect Close Loop",
    line = attr(color="red", width=3, dash= "dash"),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = true
)
tr_FECS2 = PlotlyJS.scatter(
    x = sol.t,
    y = F_EC_actual_series_val,
    mode = "lines",
    name = "S1 - Energy Consumption",
    line = attr(color="red", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)

tr_FECS6 = PlotlyJS.scatter(
    x = sol.t,
    y = F_EC_actual_series_valS6,
    mode = "dash",
    name = "S3 - Energy Consumption",
    line = attr(color="red", width=3, dash= "dash"),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)

tr_ExpS2 = PlotlyJS.scatter(
    x = sol.t,
    y = E_Exp_actual_series_val,
    mode = "lines",
    name = "S1 - Energy Expenditure",
    line = attr(color="red", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)
tr_ExpS6 = PlotlyJS.scatter(
    x = sol.t,
    y = E_Exp_actual_series_valS6,
    mode = "dash",
    name = "S3 - Energy Expenditure",
    line = attr(color="red", width=3, dash= "dash"),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)

tr_UCUWS2 = PlotlyJS.scatter(
    x = sol.t,
    y = U_CUW_series_val,
    mode = "lines",
    name = "S1 - Unitary Cost of UW",
    line = attr(color="red", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)
tr_UCUWS6 = PlotlyJS.scatter(
    x = sol.t,
    y = U_CUW_series_valS6,
    mode = "dash",
    name = "S3 - Unitary Cost of UW",
    line = attr(color="red", width=3, dash= "dash"),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)

tr_CMSS2 = PlotlyJS.scatter(
    x = sol.t,
    y = CMS_series_val,
    mode = "lines",
    name = "S1 - Cumulative Monetary Savings",
    line = attr(color="magenta", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(255,0,255,0.3)",
    showlegend = false
)
tr_CMSS6 = PlotlyJS.scatter(
    x = sol.t,
    y = CMS_series_valS6,
    mode = "dash",
    name = "S3 - Cumulative Monetary Savings",
    line = attr(color="magenta", width=3, dash= "dash"),
    fill = "tozeroy",
    fillcolor = "rgba(255,0,255,0.3)",
    showlegend = false
)


tr_SS2["xaxis"]       = "x4"; tr_SS2["yaxis"]       = "y7"
tr_SS6["xaxis"]       = "x4"; tr_SS6["yaxis"]       = "y8"
tr_FECS2["xaxis"]     = "x4"; tr_FECS2["yaxis"]       = "y9"
tr_FECS6["xaxis"]     = "x4"; tr_FECS6["yaxis"]       = "y10"
tr_ExpS2["xaxis"]       = "x4"; tr_ExpS2["yaxis"]       = "y11"
tr_ExpS6["xaxis"]       = "x4"; tr_ExpS6["yaxis"]       = "y12"
tr_UCUWS2["xaxis"]       = "x4"; tr_UCUWS2["yaxis"]       = "y13"
tr_UCUWS6["xaxis"]       = "x4"; tr_UCUWS6["yaxis"]       = "y14"
tr_CMSS2["xaxis"]       = "x4"; tr_CMSS2["yaxis"]       = "y15"
tr_CMSS6["xaxis"]       = "x4"; tr_CMSS6["yaxis"]       = "y16"



lyt2 = Layout(
    grid = attr(rows=4, columns=1, pattern="independent"),
    showlegend = true,
    height = 1300,
    width = 900,
    font = attr(size=10),
    paper_bgcolor = "white",
    plot_bgcolor = "white",
    legend = attr(
        orientation = "h",
        x = 0.5, y = -0.08,
        xanchor = "center", yanchor = "center",
        font = attr(size=14), bgcolor = "rgba(255,255,255,0)",
        borderwidth = 0.1,
        itemwidth = 120,           # Espacio horizontal reservado por item
        tracegroupgap = 10         # Espacio vertical entre grupos
    ),
    
    margin = attr(l=50, r=50, t=30, b=140),
    
    xaxis4 = attr(
        domain = [0.0, 1.0],
        anchor = "y16",
        title = "Time (months)",
        showticklabels = true,
        showgrid  = true,
        gridcolor = "lightgray",
        gridwidth = 1,
        zeroline  = false,
        showline  = true,
        linecolor = "black",
        linewidth = 1,
        tickcolor = "black",
        automargin = true,
        titlefont = attr(size=14)
    ),

    # Ejes Y (izquierda y derecha por fila)
    yaxis7 = attr(domain = [0.82, 1.0],
        title = "Useful Work Demand - S1", 
        #range = r1, 
        side = "left", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black", 
        titlefont = attr(size=14),
        automargin = true,
        range = [95,110]),
    
    yaxis8 = attr(domain = [0.82, 1.0], 
        overlaying = "y7", 
        side = "right", 
        title = "Useful Work Demand - S3", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        titlefont = attr(size=14),
        range = [95,110]),

    yaxis9 = attr(domain = [0.62, 0.80],
        title = "Enery Consumption - S1", 
        #range = r1, 
        side = "left", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black", 
        titlefont = attr(size=14),
        automargin = true,
        range = [95,110]),
    
    yaxis10 = attr(domain = [0.62, 0.80], 
        overlaying = "y9", 
        side = "right", 
        title = "Enery Consumption - S3", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        titlefont = attr(size=14),
        range = [95,110]),

    yaxis11 = attr(domain = [0.42, 0.60],
        title = "Energy Expenditure - S1", 
        #range = r1, 
        side = "left", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black", 
        titlefont = attr(size=14),
        automargin = true,
        range = [90,120]),
    
    yaxis12 = attr(domain = [0.42, 0.60], 
        overlaying = "y11", 
        side = "right", 
        title = "Energy Expenditure - S3", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        titlefont = attr(size=14),    
        range = [90,120]),

    yaxis13 = attr(domain = [0.22, 0.40],
        title = "Unitary Cost of UW - S1", 
        #range = r1, 
        side = "left", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black", 
        titlefont = attr(size=14),
        automargin = true,
        range = [0.92,1.1]),
        
    yaxis14 = attr(domain = [0.22, 0.40],
        overlaying = "y13", 
        side = "right", 
        title = "Unitary Cost of UW - S3", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        titlefont = attr(size=14),
        range = [0.9,1.1]),
    
    yaxis15 = attr(domain = [0, 0.20],
        title = "Cumulative Monetary Savings - S1", 
        #range = r1, 
        side = "left", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black", 
        titlefont = attr(size=14),
        range = [-20,10],
        automargin = true),
            
    yaxis16 = attr(domain = [0, 0.20], 
        overlaying = "y15", 
        side = "right", 
        title = "Cumulative Monetary Savings - S3", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        range = [-20,10],
        titlefont = attr(size=14))
)

color_hexes = [
    "#0B3C49",  # 1. Verde petróleo muy oscuro
    "#145E5A",  # 2. Verde azulado profundo
    "#1F8074",  # 3. Verde esmeralda medio
    "#2CA788",  # 4. Verde jade
    "#3DC99A",  # 5. Turquesa saturado
    "#56C6AA",  # 6. Verde espuma de mar
    "#88DDC4",  # 7. Menta suave
    "#ADE8D5",  # 8. Verde agua claro
    "#CFF3E6",  # 9. Verde hielo pálido
    "#E4FBF1"   # 10. Turquesa casi blanco
]

color_hexes2 = [
    "#3B0910",  # Rojo vino muy oscuro
    "#852618",  # Rojo ladrillo profundo
    "#B8461D",  # Rojo anaranjado fuerte
    "#DD6E2E",  # Naranja tostado
    "#F7943E",  # Naranja suave
    "#FDB464",  # Durazno brillante
    "#FFD796",  # Amarillo pálido cálido
    "#FFF0C4",  # Marfil anaranjado claro
    "#FFFFFF"   # Blanco
]

opacity = 0.3
annotations = [
    attr(
        text = "(a)", x = 0.5, y = 1.02,
        xref = "paper", yref = "paper",
        showarrow = false,
        font = attr(size = 12, color = "black")
    ),
    attr(
        text = "(b)", x = 0.5, y = 0.8,
        xref = "paper", yref = "paper",
        showarrow = false,
        font = attr(size = 12, color = "black")
    ),
    attr(
        text = "(c)", x = 0.5, y = 0.6,
        xref = "paper", yref = "paper",
        showarrow = false,
        font = attr(size = 12, color = "black")
    ),
    attr(
        text = "(d)", x = 0.5, y = 0.4,
        xref = "paper", yref = "paper",
        showarrow = false,
        font = attr(size = 12, color = "black")
        )
        ,
        attr(
            text = "(e)", x = 0.5, y = 0.2,
            xref = "paper", yref = "paper",
            showarrow = false,
            font = attr(size = 12, color = "black")
            )
]

lyt2[:annotations] = annotations

stylize_stream!(tr_SS2, color_hexes[1], opacity)
stylize_stream!(tr_SS6, color_hexes2[1], opacity)
stylize_stream!(tr_FECS2, color_hexes[1], opacity)
stylize_stream!(tr_FECS6, color_hexes2[1], opacity)
stylize_stream!(tr_ExpS2, color_hexes[1], opacity)
stylize_stream!(tr_ExpS6, color_hexes2[1], opacity)
stylize_stream!(tr_UCUWS2, color_hexes[1], opacity)
stylize_stream!(tr_UCUWS6, color_hexes2[1], opacity)
stylize_stream!(tr_CMSS2, color_hexes[1], opacity)
stylize_stream!(tr_CMSS6, color_hexes2[1], opacity)

#fig2 = Plot([tr_SS2, tr_SS6, tr_FECS2, tr_FECS6, tr_ExpS2, tr_ExpS6, tr_UCUWS2, tr_UCUWS6, tr_CMSS2, tr_CMSS6], lyt2)
fig2 = Plot([tr_SS2, tr_SS6, tr_FECS2, tr_FECS6, tr_ExpS2, tr_ExpS6, tr_UCUWS2, tr_UCUWS6, tr_CMSS2, tr_CMSS6], lyt2)
#fig2 = Plot([ tr_SS6], lyt2)
display(fig2)
savefig(fig2, "Rebote directo en lazo abierto vs lazo cerrado.pdf"; width=900, height=1200)
savefig(fig2, "Rebote directo en lazo abierto vs lazo cerrado.png"; width=900, height=1200)


ps4 = ( # Usando NamedTuple para parámetros
    # Parámetros Base del Sistema
    S_base = 100.0,        # Demanda base de servicio útil (unidades de demanda/mes)
    epsilon_0 = 1.0,       # Eficiencia inicial (adimensional, normalizada)
    P_E_base = 1,          # Precio base de la energía (p.u./unidad de energía)

    # Parámetros de la Mejora de Eficiencia
    M_IE = 0.05,           # Magnitud de la mejora de eficiencia (20%)
    t_IE = 2.0,            # Tiempo de activación de la mejora de eficiencia (mes)

    # Parámetros del Efecto Rebote Directo
    eta_epsilon_S = 1.5,   # Elasticidad eficiencia del servicio S (ej. rebote del 30%)
    tau_D = 2.0,           # Tiempo de retardo característico para el DRE (meses)
    N_delay = 2,           # Orden del retardo de Erlang (debe ser >= 1)

    # Parámetros de la Política Fiscal (Impuesto)
    P_T = 0.1, #P_T = 0.215 (Iguala consumo de energia anual)            # Magnitud del impuesto (10% fraccional sobre el precio base)
    t_T = 6,            # Tiempo de activación del impuesto (mes)
    
    # Elasticidades
    eta_P = -0.2,          # Elasticidad precio de la demanda de servicio S
    eta_S_CMS = 0.8,         # Elasticidad de S respecto a CMS (positiva)

    # Parámetros para Ahorro Monetario Acumulado (CMS)
    # Presupuesto de Energía Base: Gasto energético inicial
    EnergyBudget_base = 1 * (100.0 / 1.0)# (P_E_base * (S_base / epsilon_0)) (p.u./mes)
)

# --- 3. Definición de Condiciones Iniciales y Rango de Tiempo ---
println("Definiendo condiciones iniciales y rango de tiempo...")

if ps3.N_delay < 1 
    error("N_delay (orden del retardo de Erlang) debe ser al menos 1 para esta implementación con retardo Erlang.")
end
u0 = zeros(ps3.N_delay + 1) # [L1_0, ..., LN_0, CMS_0]

tspan = (0.0, 12.0) 
simulation_times = range(tspan[1], tspan[2], step=0.01) # Paso más pequeño

# --- 4. Configuración y Solución del Problema de EDO ---
println("Configurando y resolviendo el problema de EDO...")
probS4 = ODEProblem(energy_rebound_model_unconstrained_budget!, u0, tspan, ps4)
solS4 = solve(probS4, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=simulation_times)
println("Simulación completada.")

#S_actual_series_valS6, F_EC_actual_series_valS6, E_Exp_actual_series_valS6, E_P_series_valS6, epsilon_t_series_valS6,X_DRE_series_valS6 = SolSDARE(solS6)
S_actual_series_valS4, F_EC_actual_series_valS4, E_Exp_actual_series_valS4, U_CUW_series_valS4, E_P_series_valS4, epsilon_t_series_valS4, X_DRE_series_valS4, DRE_V_series_valS4, CMS_series_valS4 = SolSDARE(solS4, ps4)

tr_SS4 = PlotlyJS.scatter(
    x = sol.t,
    y = S_actual_series_valS4,
    mode = "lines",
    name = "Scenario 4 - Rebound Effect Close Loop - With Tax intervention",
    line = attr(color="purple", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(50,0,50,0.3)",
    showlegend = true
)

tr_SS6 = PlotlyJS.scatter(
    x = solS6.t,
    y = S_actual_series_valS6,
    mode = "lines",
    name = "Scenario 3 - Rebound Effect Close Loop - Without Tax intervention",
    line = attr(color="red", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = true
)
tr_FECS4 = PlotlyJS.scatter(
    x = sol.t,
    y = F_EC_actual_series_valS4,
    mode = "lines",
    name = "S4 - Energy Consumption",
    line = attr(color="red", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)

tr_FECS6 = PlotlyJS.scatter(
    x = sol.t,
    y = F_EC_actual_series_valS6,
    mode = "lines",
    name = "S3 - Energy Consumption",
    line = attr(color="red", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)

tr_ExpS4 = PlotlyJS.scatter(
    x = sol.t,
    y = E_Exp_actual_series_valS4,
    mode = "lines",
    name = "S4 - Energy Expenditure",
    line = attr(color="red", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)
tr_ExpS6 = PlotlyJS.scatter(
    x = sol.t,
    y = E_Exp_actual_series_valS6,
    mode = "lines",
    name = "S3 - Energy Expenditure",
    line = attr(color="red", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)

tr_UCUWS4 = PlotlyJS.scatter(
    x = sol.t,
    y = U_CUW_series_valS4,
    mode = "lines",
    name = "S4 - Unitary Cost of UW",
    line = attr(color="red", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)
tr_UCUWS6 = PlotlyJS.scatter(
    x = sol.t,
    y = U_CUW_series_valS6,
    mode = "lines",
    name = "S3 - Unitary Cost of UW",
    line = attr(color="red", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(10,10,10,0.10)",
    showlegend = false
)

tr_CMSS4 = PlotlyJS.scatter(
    x = sol.t,
    y = CMS_series_valS4,
    mode = "lines",
    name = "S4 - Cumulative Monetary Savings",
    line = attr(color="magenta", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(255,0,255,0.3)",
    showlegend = false
)
tr_CMSS6 = PlotlyJS.scatter(
    x = sol.t,
    y = CMS_series_valS6,
    mode = "lines",
    name = "S3 - Cumulative Monetary Savings",
    line = attr(color="magenta", width=3),
    fill = "tozeroy",
    fillcolor = "rgba(255,0,255,0.3)",
    showlegend = false
)


tr_SS6["xaxis"]       = "x5"; tr_SS6["yaxis"]       = "y17"
tr_SS4["xaxis"]       = "x5"; tr_SS4["yaxis"]       = "y18"
tr_FECS6["xaxis"]     = "x5"; tr_FECS6["yaxis"]       = "y19"
tr_FECS4["xaxis"]     = "x5"; tr_FECS4["yaxis"]       = "y20"
tr_ExpS6["xaxis"]       = "x5"; tr_ExpS6["yaxis"]       = "y21"
tr_ExpS4["xaxis"]       = "x5"; tr_ExpS4["yaxis"]       = "y22"
tr_UCUWS6["xaxis"]       = "x5"; tr_UCUWS6["yaxis"]       = "y23"
tr_UCUWS4["xaxis"]       = "x5"; tr_UCUWS4["yaxis"]       = "y24"
tr_CMSS6["xaxis"]       = "x5"; tr_CMSS6["yaxis"]       = "y25"
tr_CMSS4["xaxis"]       = "x5"; tr_CMSS4["yaxis"]       = "y26"



lyt3 = Layout(
    grid = attr(rows=4, columns=1, pattern="independent"),
    showlegend = true,
    height = 1200,
    width = 900,
    font = attr(size=14),
    paper_bgcolor = "white",
    plot_bgcolor = "white",
    legend = attr(
        orientation = "h",
        x = 0.5, y = -0.08,
        xanchor = "center", yanchor = "center",
        font = attr(size=14), bgcolor = "rgba(255,255,255,0)",
        borderwidth = 0.1,
        itemwidth = 120,           # Espacio horizontal reservado por item
        tracegroupgap = 10         # Espacio vertical entre grupos
    ),
    margin = attr(l=50, r=50, t=30, b=140),
    
    xaxis5 = attr(
        domain = [0.0, 1.0],
        anchor = "y26",
        title = "Time (months)",
        showticklabels = true,
        showgrid  = true,
        gridcolor = "lightgray",
        gridwidth = 1,
        zeroline  = false,
        showline  = true,
        linecolor = "black",
        linewidth = 1,
        tickcolor = "black",
        automargin = true,
        titlefont = attr(size=14)
    ),

    # Ejes Y (izquierda y derecha por fila)
    yaxis17 = attr(domain = [0.82, 1.0],
        title = "Useful Work Demand - S3", 
        #range = r1, 
        side = "left", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black", 
        titlefont = attr(size=14),
        automargin = true,
        range = [95,110]),
    
    yaxis18 = attr(domain = [0.82, 1.0], 
        overlaying = "y17", 
        side = "right", 
        title = "Useful Work Demand - S4", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        titlefont = attr(size=14),
        range = [95,110]),

    yaxis19 = attr(domain = [0.62, 0.80],
        title = "Enery Consumption - S3", 
        #range = r1, 
        side = "left", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black", 
        titlefont = attr(size=14),
        automargin = true,
        range = [85,110]),
    
    yaxis20 = attr(domain = [0.62, 0.80], 
        overlaying = "y19", 
        side = "right", 
        title = "Enery Consumption - S4", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        titlefont = attr(size=14),
        range = [85,110]),

    yaxis21 = attr(domain = [0.42, 0.60],
        title = "Energy Expenditure - S3", 
        #range = r1, 
        side = "left", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black", 
        titlefont = attr(size=14),
        automargin = true,
        range = [90,120]),
    
    yaxis22 = attr(domain = [0.42, 0.60], 
        overlaying = "y21", 
        side = "right", 
        title = "Energy Expenditure - S4", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        titlefont = attr(size=14),    
        range = [90,120]),

    yaxis23 = attr(domain = [0.22, 0.40],
        title = "Unitary Cost of UW - S3", 
        #range = r1, 
        side = "left", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black", 
        titlefont = attr(size=14),
        automargin = true,
        range = [0.9,1.1]),
        
    yaxis24 = attr(domain = [0.22, 0.40],
        overlaying = "y23", 
        side = "right", 
        title = "Unitary Cost of UW - S4", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        titlefont = attr(size=14),
        range = [0.9,1.1]),
    
    yaxis25 = attr(domain = [0, 0.20],
        title = "Cumulative Monetary Savings - S3", 
        #range = r1, 
        side = "left", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black", 
        titlefont = attr(size=14),
        range = [-20,10],
        automargin = true),
            
    yaxis26 = attr(domain = [0, 0.20], 
        overlaying = "y25", 
        side = "right", 
        title = "Cumulative Monetary Savings - S4", 
        zeroline = true, 
        showline = true, 
        linecolor = "black", 
        linewidth = 1, 
        tickcolor = "black",
        range = [-20,10],
        titlefont = attr(size=14))
)

color_hexes = [
    "#0B3C49",  # 1. Verde petróleo muy oscuro
    "#145E5A",  # 2. Verde azulado profundo
    "#1F8074",  # 3. Verde esmeralda medio
    "#2CA788",  # 4. Verde jade
    "#3DC99A",  # 5. Turquesa saturado
    "#56C6AA",  # 6. Verde espuma de mar
    "#88DDC4",  # 7. Menta suave
    "#ADE8D5",  # 8. Verde agua claro
    "#CFF3E6",  # 9. Verde hielo pálido
    "#E4FBF1"   # 10. Turquesa casi blanco
]

color_hexes2 = [
    "#3B0910",  # Rojo vino muy oscuro
    "#852618",  # Rojo ladrillo profundo
    "#B8461D",  # Rojo anaranjado fuerte
    "#DD6E2E",  # Naranja tostado
    "#F7943E",  # Naranja suave
    "#FDB464",  # Durazno brillante
    "#FFD796",  # Amarillo pálido cálido
    "#FFF0C4",  # Marfil anaranjado claro
    "#FFFFFF"   # Blanco
]

opacity = 0.3

stylize_stream!(tr_SS6, color_hexes[1], opacity)
stylize_stream!(tr_SS4, color_hexes2[1], opacity)
stylize_stream!(tr_FECS6, color_hexes[1], opacity)
stylize_stream!(tr_FECS4, color_hexes2[1], opacity)
stylize_stream!(tr_ExpS6, color_hexes[1], opacity)
stylize_stream!(tr_ExpS4, color_hexes2[1], opacity)
stylize_stream!(tr_UCUWS6, color_hexes[1], opacity)
stylize_stream!(tr_UCUWS4, color_hexes2[1], opacity)
stylize_stream!(tr_CMSS6, color_hexes[1], opacity)
stylize_stream!(tr_CMSS4, color_hexes2[1], opacity)

#fig2 = Plot([tr_SS2, tr_SS6, tr_FECS2, tr_FECS6, tr_ExpS2, tr_ExpS6, tr_UCUWS2, tr_UCUWS6, tr_CMSS2, tr_CMSS6], lyt2)
fig3 = Plot([tr_SS6, tr_SS4, tr_FECS6, tr_FECS4, tr_ExpS6, tr_ExpS4, tr_UCUWS6, tr_UCUWS4, tr_CMSS6, tr_CMSS4], lyt3)
#fig2 = Plot([ tr_SS6], lyt2)
display(fig3)
savefig(fig3, "Intervención fiscal y respuesta del rebote.pdf"; width=900, height=1200)
savefig(fig3, "Intervención fiscal y respuesta del rebote.png"; width=900, height=1200)





##############################################################################
# Definicion peak_DRE para analisis de sensibilidad
##############################################################################
function peak_DRE(θ::Vector{<:Real})
    # Actualiza los parámetros inciertos que quieres analizar
    p = merge(p1, (;
        eta_epsilon_S = θ[1],   # elasticidad rebote
        tau_D         = θ[2],   # retardo
        eta_P         = θ[3]    # elasticidad precio
    ))

    # Condiciones iniciales y problema de EDO
    u0   = zeros(p.N_delay + 1)                          # [L1,...,L_N,CMS]
    prob = ODEProblem(energy_rebound_model_unconstrained_budget!,
                      u0, (0.0, 12.0), p)
    sol  = solve(prob, Tsit5(), saveat = 0.25)

    # El DRE(t) es el último estado del retardo Erlang
    DRE_series = sol[p.N_delay, :]   # L_N(t)
    return maximum(DRE_series)       # pico del rebote directo
end


##############################################################################
#  ANALISIS DE SENSIBILIDAD 
##############################################################################
using GlobalSensitivity, Random, Statistics

# 1. RANGOS DE INCERTIDUMBRE [min,max] para cada parámetro
bounds = [
    [1.0, 2.0],     # η_ε_S   (elasticidad rebote)
    [1.0, 4.0],     # τ_D     (retardo, meses)
    [-0.8, -0.2]    # η_P     (elasticidad precio)
]

# 2. MÉTODO SOBOL–SALTELLI
sobol_method = GlobalSensitivity.Sobol()

sobol_res = GlobalSensitivity.gsa(
    peak_DRE,                 # modelo: devuelve métrica escalar
    sobol_method,             # método
    bounds;                   # rangos
    samples = 1_000
)

println("── SOBOL GSA ──")
println("S₁  (primer orden) : ", sobol_res.S1)
println("S_T (total)        : ", sobol_res.ST)

# 3. ELASTICIDADES ±10 por ciento
function elasticity(model, idx; δ = 0.10)
    θ_mid = [mean(b) for b in bounds]
    y₀    = model(θ_mid)
    θ_up  = copy(θ_mid); θ_up[idx] *= 1 + δ
    θ_dn  = copy(θ_mid); θ_dn[idx] *= 1 - δ
    ((model(θ_up) - y₀) / y₀ + (y₀ - model(θ_dn)) / y₀) / (2δ)
end

elasticities = [elasticity(peak_DRE, i) for i in 1:length(bounds)]

println("── ELASTICIDADES (±10 por ciento) ──")
println("η_ε_S :", elasticities[1])
println("τ_D   :", elasticities[2])
println("η_P   :", elasticities[3])


##############################################################################
# Sensibilidad global (Sobol) — incluye el impuesto P_T
# Parámetros analizados:
#   θ₁ = η_ε_S   (elasticidad rebote:   0.5 – 3.0)
#   θ₂ = τ_D     (retardo, meses:       0.5 – 6.0)
#   θ₃ = η_P     (elasticidad precio:  -1.2 – 0.0)
#   θ₄ = P_T     (impuesto ad valorem:  0.00 – 0.30)
##############################################################################

using GlobalSensitivity
using QuasiMonteCarlo
using Random, Statistics
import QuasiMonteCarlo: SobolSample, Shift

# ---------------------------------------------------------------------------
# 1.  Wrapper del modelo (usa tu función existente peak_DRE pero con 4 params)
# ---------------------------------------------------------------------------
function peak_DRE_with_tax(θ::Vector{<:Real})
    p = merge(p1, (;
        eta_epsilon_S = θ[1],
        tau_D         = θ[2],
        eta_P         = θ[3],
        P_T           = θ[4]         # ← impuesto
    ))

    u0    = zeros(p.N_delay + 1)
    prob  = ODEProblem(energy_rebound_model_unconstrained_budget!, u0, (0.0, 12.0), p)
    sol   = solve(prob, Tsit5(), saveat = 0.25)

    return maximum(sol[p.N_delay, :])       # mismo estadístico que en tu primer análisis
end

# ---------------------------------------------------------------------------
# 2.  Rangos de incertidumbre
# ---------------------------------------------------------------------------
bounds = [
    [0.5, 3.0],      # η_ε_S
    [0.5, 6.0],      # τ_D
    [-1.2, 0.0],     # η_P
    [0.00, 0.30]     # P_T
]

# ---------------------------------------------------------------------------
# 3.  Sampler Sobol con desplazamiento aleatorio (elimina advertencia QMC)
# ---------------------------------------------------------------------------
sampler = SobolSample(R = Shift())

# ---------------------------------------------------------------------------
# 4.  Análisis Sobol–Saltelli (primer y total orden)
# ---------------------------------------------------------------------------
sobol_res = gsa(
    peak_DRE_with_tax,     # modelo con 4 parámetros
    Sobol(),               # método (primer & total orden)
    bounds;
    samples  = 3_000,      # N base; ajusta según precisión deseada
    sampler  = sampler
)

println("── SOBOL (peak_DRE + impuesto) ──")
println("S₁  :", sobol_res.S1)
println("S_T :", sobol_res.ST)

# ---------------------------------------------------------------------------
# 5.  Elasticidades ±10 % para interpretación rápida
# ---------------------------------------------------------------------------
function elasticity(model, idx; δ = 0.10)
    θmid = [mean(b) for b in bounds]
    y₀   = model(θmid)
    θup  = copy(θmid); θup[idx] *= 1 + δ
    θdn  = copy(θmid); θdn[idx] *= 1 - δ
    ((model(θup) - y₀)/y₀ + (y₀ - model(θdn))/y₀) / (2δ)
end

elastic = [elasticity(peak_DRE_with_tax, i) for i in 1:length(bounds)]

println("── ELASTICIDADES (±10 %) ──")
println("η_ε_S :", elastic[1])
println("τ_D   :", elastic[2])
println("η_P   :", elastic[3])
println("P_T   :", elastic[4])


##############################################################################
# SENSIBILIDAD SOBOL – Métrica: Servicio energético S_actual al mes 12
##############################################################################
using GlobalSensitivity
using QuasiMonteCarlo
using Random, Statistics
import QuasiMonteCarlo: SobolSample, Shift          # símbolos no exportados

# ---------------------------------------------------------------------------
# 1.  Wrapper => S_actual en t = 12 meses
# ---------------------------------------------------------------------------
function final_service_with_tax(θ::Vector{<:Real})
    # --- Actualiza parámetros inciertos ------------------------------------
    p = merge(p1, (;
        eta_epsilon_S = θ[1],      # elasticidad rebote
        tau_D         = θ[2],      # retardo
        eta_P         = θ[3],      # elasticidad precio
        P_T           = θ[4]       # impuesto ad valorem
    ))

    # --- Integra el modelo --------------------------------------------------
    u0   = zeros(p.N_delay + 1)
    prob = ODEProblem(energy_rebound_model_unconstrained_budget!,
                      u0, (0.0, 12.0), p)
    sol  = solve(prob, Tsit5())                 # sin saveat; basta último paso

    # --- Recalcula variables algebraicas SOLO para t = 12 ------------------
    # Usa la misma lógica que en SolSDARE
    state_f = sol.u[end]                       # vector de estados finales
    L_N     = state_f[p.N_delay]               # DRE_V(t=12)
    CMS_f   = state_f[p.N_delay + 1]

    I_E     = p.M_IE * (12.0 ≥ p.t_IE ? 1.0 : 0.0)
    ε_t     = p.epsilon_0 + I_E
    Tax_val = p.P_T * (12.0 ≥ p.t_T ? 1.0 : 0.0)
    Tax_eff = (L_N > 0 && Tax_val > 0) ? Tax_val : 0.0

    S_reb   = p.S_base * (1 + L_N)
    S_pol   = S_reb * (1 + p.eta_P * Tax_eff)
    cms_eff = p.eta_S_CMS * (CMS_f / p.EnergyBudget_base)
    S_act   = max(0.0, S_pol * (1 + cms_eff))   # <-- MÉTRICA buscada

    return S_act
end

# ---------------------------------------------------------------------------
# 2.  Rangos de incertidumbre (4 parámetros)
# ---------------------------------------------------------------------------
bounds = [
    [0.5, 3.0],      # η_ε_S
    [0.5, 6.0],      # τ_D
    [-1.2, 0.0],     # η_P
    [0.00, 0.30]     # P_T
]

# ---------------------------------------------------------------------------
# 3.  Sampler Sobol con desplazamiento aleatorio (Shift)  –  sin advertencia
# ---------------------------------------------------------------------------
sampler = SobolSample(Shift())          # 4-dim Sobol + random shift

# ---------------------------------------------------------------------------
# 4.  Análisis Sobol – primer y total orden
# ---------------------------------------------------------------------------
sobol_res = gsa(
    final_service_with_tax,          # modelo
    Sobol(),                         # método
    bounds;                          # rangos
    samples = 3_000,                 # N base
    sampler = sampler                # ← keyword correcto
)

println("── SOBOL (Servicio energético final) ──")
println("S₁  :", sobol_res.S1)
println("S_T :", sobol_res.ST)

# ---------------------------------------------------------------------------
# 5.  Elasticidades ±10 % para interpretación rápida
# ---------------------------------------------------------------------------
function elasticity(model, idx; δ = 0.10)
    θmid = [mean(b) for b in bounds]
    y₀   = model(θmid)
    θup  = copy(θmid); θup[idx] *= 1 + δ
    θdn  = copy(θmid); θdn[idx] *= 1 - δ
    ((model(θup) - y₀)/y₀ + (y₀ - model(θdn))/y₀) / (2δ)
end

elastic = [elasticity(final_service_with_tax, i) for i in 1:length(bounds)]

println("── ELASTICIDADES (Servicio final ±10 %) ──")
println("η_ε_S :", elastic[1])
println("τ_D   :", elastic[2])
println("η_P   :", elastic[3])
println("P_T   :", elastic[4])



##############################################################################
# SENSIBILIDAD SOBOL – Métrica: Servicio energético S_actual al mes 12
##############################################################################

using GlobalSensitivity
using QuasiMonteCarlo
using Random, Statistics
import QuasiMonteCarlo: SobolSample, Shift          # símbolos no exportados

# ---------------------------------------------------------------------------
# 1.  Wrapper => S_actual en t = 12 meses
# ---------------------------------------------------------------------------
function final_service_with_tax(θ::Vector{<:Real})
    # --- Actualiza parámetros inciertos ------------------------------------
    p = merge(p1, (;
        eta_epsilon_S = θ[1],      # elasticidad rebote
        tau_D         = θ[2],      # retardo
        eta_P         = θ[3],      # elasticidad precio
        P_T           = θ[4]       # impuesto ad valorem
    ))

    # --- Integra el modelo --------------------------------------------------
    u0   = zeros(p.N_delay + 1)
    prob = ODEProblem(energy_rebound_model_unconstrained_budget!,
                      u0, (0.0, 12.0), p)
    sol  = solve(prob, Tsit5())                 # sin saveat; basta último paso

    # --- Recalcula variables algebraicas SOLO para t = 12 ------------------
    # Usa la misma lógica que en SolSDARE
    state_f = sol.u[end]                       # vector de estados finales
    L_N     = state_f[p.N_delay]               # DRE_V(t=12)
    CMS_f   = state_f[p.N_delay + 1]

    I_E     = p.M_IE * (12.0 ≥ p.t_IE ? 1.0 : 0.0)
    ε_t     = p.epsilon_0 + I_E
    Tax_val = p.P_T * (12.0 ≥ p.t_T ? 1.0 : 0.0)
    Tax_eff = (L_N > 0 && Tax_val > 0) ? Tax_val : 0.0

    S_reb   = p.S_base * (1 + L_N)
    S_pol   = S_reb * (1 + p.eta_P * Tax_eff)
    cms_eff = p.eta_S_CMS * (CMS_f / p.EnergyBudget_base)
    S_act   = max(0.0, S_pol * (1 + cms_eff))   # <-- MÉTRICA buscada

    return S_act
end

# ---------------------------------------------------------------------------
# 2.  Rangos de incertidumbre (4 parámetros)
# ---------------------------------------------------------------------------
bounds = [
    [0.5, 3.0],      # η_ε_S
    [0.5, 6.0],      # τ_D
    [-1.2, 0.0],     # η_P
    [0.00, 0.30]     # P_T
]

# ---------------------------------------------------------------------------
# 3.  Sampler Sobol con desplazamiento aleatorio (Shift)  –  sin advertencia
# ---------------------------------------------------------------------------
sampler = SobolSample(Shift())          # 4-dim Sobol + random shift

# ---------------------------------------------------------------------------
# 4.  Análisis Sobol – primer y total orden
# ---------------------------------------------------------------------------
sobol_res = gsa(
    final_service_with_tax,          # modelo
    Sobol(),                         # método
    bounds;                          # rangos
    samples = 3_000,                 # N base
    sampler = sampler                # ← keyword correcto
)

println("── SOBOL (Servicio energético final) ──")
println("S₁  :", sobol_res.S1)
println("S_T :", sobol_res.ST)

# ---------------------------------------------------------------------------
# 5.  Elasticidades ±10 % para interpretación rápida
# ---------------------------------------------------------------------------
function elasticity(model, idx; δ = 0.10)
    θmid = [mean(b) for b in bounds]
    y₀   = model(θmid)
    θup  = copy(θmid); θup[idx] *= 1 + δ
    θdn  = copy(θmid); θdn[idx] *= 1 - δ
    ((model(θup) - y₀)/y₀ + (y₀ - model(θdn))/y₀) / (2δ)
end

elastic = [elasticity(final_service_with_tax, i) for i in 1:length(bounds)]

println("── ELASTICIDADES (Servicio final ±10 %) ──")
println("η_ε_S :", elastic[1])
println("τ_D   :", elastic[2])
println("η_P   :", elastic[3])
println("P_T   :", elastic[4])


##############################################################################
# SENSIBILIDAD SOBOL – Métrica: Energía consumida F_EC al mes 12
##############################################################################
using GlobalSensitivity
using QuasiMonteCarlo
using Random, Statistics
import QuasiMonteCarlo: SobolSample, Shift          # constructores no exportados

# ---------------------------------------------------------------------------
# 1.  Wrapper que devuelve F_EC(t = 12 meses)
# ---------------------------------------------------------------------------
function final_energy_with_tax(θ::Vector{<:Real})
    # --- 1.1 Actualizar los parámetros inciertos ---------------------------
    p = merge(p1, (;
        eta_epsilon_S = θ[1],      # elasticidad rebote
        tau_D         = θ[2],      # retardo
        eta_P         = θ[3],      # elasticidad precio
        P_T           = θ[4]       # impuesto ad-valorem
    ))

    # --- 1.2 Integrar el modelo --------------------------------------------
    u0   = zeros(p.N_delay + 1)
    prob = ODEProblem(energy_rebound_model_unconstrained_budget!, u0,
                      (0.0, 12.0), p)
    sol  = solve(prob, Tsit5())                 # basta la solución final

    # --- 1.3 Recalcular variables algebraicas en t = 12 --------------------
    state_f = sol.u[end]
    L_N     = state_f[p.N_delay]                # DRE_V(12 m)
    CMS_f   = state_f[p.N_delay + 1]

    I_E     = p.M_IE * (12.0 ≥ p.t_IE ? 1.0 : 0.0)
    ε_t     = p.epsilon_0 + I_E
    Tax_val = p.P_T * (12.0 ≥ p.t_T ? 1.0 : 0.0)
    Tax_eff = (L_N > 0 && Tax_val > 0) ? Tax_val : 0.0
    P_E_t   = p.P_E_base * (1 + Tax_val)

    S_reb   = p.S_base * (1 + L_N)
    S_pol   = S_reb * (1 + p.eta_P * Tax_eff)
    cms_eff = p.eta_S_CMS * (CMS_f / p.EnergyBudget_base)
    S_act   = max(0.0, S_pol * (1 + cms_eff))

    F_EC_t  = ε_t > 0 ? S_act / ε_t : 0.0       # ENERGÍA CONSUMIDA estabilizada
    return F_EC_t
end

# ---------------------------------------------------------------------------
# 2.  Definir rangos de incertidumbre
# ---------------------------------------------------------------------------
bounds = [
    [0.5, 3.0],      # η_ε_S  (elasticidad rebote)
    [0.5, 6.0],      # τ_D    (retardo, meses)
    [-1.2, 0.0],     # η_P    (elasticidad precio)
    [0.00, 0.30]     # P_T    (impuesto)
]

# ---------------------------------------------------------------------------
# 3.  Sampler Sobol con desplazamiento aleatorio — suprime advertencia QMC
# ---------------------------------------------------------------------------
sampler = SobolSample(Shift())          # 4-dimensiones implícitas

# ---------------------------------------------------------------------------
# 4.  Análisis Sobol (primer y total orden)
# ---------------------------------------------------------------------------
sobol_res = gsa(final_energy_with_tax, Sobol(), bounds; 
                samples = 3_000,
                sampler = sampler)

println("── SOBOL (Energía consumida final) ──")
println("S₁  :", sobol_res.S1)
println("S_T :", sobol_res.ST)

# ---------------------------------------------------------------------------
# 5.  Elasticidades ±10 %  para interpretación de política
# ---------------------------------------------------------------------------
function elasticity(model, idx; δ = 0.10)
    θmid = [mean(b) for b in bounds]
    y₀   = model(θmid)
    θup  = copy(θmid); θup[idx] *= 1 + δ
    θdn  = copy(θmid); θdn[idx] *= 1 - δ
    ((model(θup) - y₀)/y₀ + (y₀ - model(θdn))/y₀) / (2δ)
end

elastic = [elasticity(final_energy_with_tax, i) for i in 1:length(bounds)]

println("── ELASTICIDADES (Energía final ±10 %) ──")
println("η_ε_S :", elastic[1])
println("τ_D   :", elastic[2])
println("η_P   :", elastic[3])
println("P_T   :", elastic[4])


##############################################################################
# SENSIBILIDAD DE AUTO-BALANCEO (σ_S) RESPECTO A η_S_CMS
##############################################################################
using GlobalSensitivity, QuasiMonteCarlo, Random, Statistics
import QuasiMonteCarlo: SobolSample, Shift

# ---------- 1. Wrapper: devuelve σ_S en los últimos 3 meses  ----------------
function sigma_S_CMS(θ_cms)
    p = merge(p1, (; eta_S_CMS = θ_cms[1]))   # sólo este parámetro varía

    u0   = zeros(p.N_delay + 1)
    prob = ODEProblem(energy_rebound_model_unconstrained_budget!,
                      u0, (0.0, 12.0), p)
    sol  = solve(prob, Tsit5(), saveat = 0.25)

    # Reconstruir S(t) serie completa
    S_series, _, _, _... = SolSDARE(sol, p)
    idx = findall(t -> t ≥ 9.0, sol.t)         # últimos 3 meses
    return std(S_series[idx])
end

# ---------- 2. Rango para η_S_CMS ------------------------------------------
bounds = [[-0.6, 0.6]]                        # un solo parámetro

# ---------- 3. Muestreo Sobol aleatorizado ---------------------------------
sampler = SobolSample(Shift())

sobol_res = gsa(sigma_S_CMS, Sobol(), bounds;
                samples = 1_000,
                sampler = sampler)

println("Índice Sobol (primer orden) = ", sobol_res.S1[1])
println("Elasticidad local (±10 %)   = ",
        (sigma_S_CMS([0.66])-sigma_S_CMS([0.54]))/sigma_S_CMS([0.60])/0.12)



##############################################################################
# MODELO ACOPLADO COMPLETO (MICRO + MACRO)
# Loops implementados:
#  - Demanda S → F_EC
#  - F_EC → Investment Signal → Investment Decision → Generation Park
#  - Generation Park → Generation Reserve → Energy Security
#  - Energy Security → Energy Price
#  - Energy Price → Gasto, CMS y S
##############################################################################

using DifferentialEquations

# 1. Parámetros del modelo full (Se pueden modificar los valores para ver como se comportan los index del Trilema)
p_full = (
    # Parámetros base micro
    S_base = 100.0,
    epsilon_0 = 1.0,
    P_E_base = 1.0,

    M_IE = 0.05,
    t_IE = 2.0,

    eta_epsilon_S = 1.5,
    tau_D = 2.0,
    N_delay = 3,

    P_T = 0,       # (Mostrar graficas de los index con y sin impuesto)                   
    t_T = 6.0,

    eta_P = -0.2,
    eta_S_CMS = 0.8,

    EnergyBudget_base = 1.0 * (100.0 / 1.0),

    # Parámetros macro nuevos
    reserve_ratio    = 0.15,   # margen de reserva objetivo (15 %)
    tau_signal       = 0.8,    # tiempo de ajuste del investment signal
    tau_decision     = 1.5,    # tiempo de ajuste de investment decision
    tau_GP           = 3.0,    # inercia del parque de generación
    tau_Q            = 2.0,    # suavizado de la demanda esperada
    k_price_security = 0.4,     # sensibilidad del precio a la seguridad
)

##############################################################################
# 2. Dinámica acoplada: energy_rebound_model_full!
# Estados:
#   u[1:N_delay]          = L[i] (retardo Erlang del DRE)
#   u[N_delay+1]          = CMS
#   u[N_delay+2]          = GP   (Generation Park)
#   u[N_delay+3]          = IS   (Investment Signal)
#   u[N_delay+4]          = ID   (Investment Decision)
#   u[N_delay+5]          = Q    (demanda energética suavizada)
##############################################################################

function energy_rebound_model_full!(du, u, p, t)

    N_delay = Int(p.N_delay)

    # Estados micro
    L   = u[1:N_delay]
    CMS = u[N_delay + 1]

    # Estados macro
    GP = u[N_delay + 2]
    IS = u[N_delay + 3]
    ID = u[N_delay + 4]
    Q  = u[N_delay + 5]

    # Parámetros micro
    S_base     = p.S_base
    epsilon_0  = p.epsilon_0
    P_E_base   = p.P_E_base

    M_IE       = p.M_IE
    t_IE       = p.t_IE

    eta_epsilon_S = p.eta_epsilon_S
    tau_D         = p.tau_D

    P_T   = p.P_T
    t_T   = p.t_T
    eta_P = p.eta_P
    eta_S_CMS = p.eta_S_CMS

    EnergyBudget_base = p.EnergyBudget_base

    # Parámetros macro
    reserve_ratio    = p.reserve_ratio
    tau_signal       = p.tau_signal
    tau_decision     = p.tau_decision
    tau_GP           = p.tau_GP
    tau_Q            = p.tau_Q
    k_price_security = p.k_price_security

    # 2.1 Mejora de eficiencia y DRE
    I_E_t         = M_IE * (t >= t_IE ? 1.0 : 0.0)
    epsilon_t_val = epsilon_0 + I_E_t
    X_DRE_t       = eta_epsilon_S * I_E_t
    DRE_V_t       = L[N_delay]

    # 2.2 Tax
    Tax_val_t = P_T * (t >= t_T ? 1.0 : 0.0)

    # 2.3 Security index y precio de la energía
    # Q es una demanda suavizada que evita bucles algebraicos
    security_index_t = if Q > 1e-6
        (GP - Q) / Q
    else
        reserve_ratio
    end

    price_sec_factor = 1.0 + k_price_security * (reserve_ratio - security_index_t)
    price_sec_factor = max(0.1, price_sec_factor)  # evitar precio negativo

    E_P_t = P_E_base * (1.0 + Tax_val_t) * price_sec_factor

    # Desviación relativa del precio respecto al base
    price_dev = (E_P_t / P_E_base) - 1.0

    # 2.4 Demanda de servicio útil S(t)
    S_rebound_primary_t   = S_base * (1.0 + DRE_V_t)
    S_affected_by_policy  = S_rebound_primary_t * (1.0 + eta_P * price_dev)
    S_affected_by_policy  = max(0.0, S_affected_by_policy)

    cms_effect_factor = (EnergyBudget_base != 0.0) ?
        (eta_S_CMS * (CMS / EnergyBudget_base)) : 0.0

    S_actual_t = S_affected_by_policy * (1.0 + cms_effect_factor)
    S_actual_t = max(0.0, S_actual_t)

    # 2.5 Consumo y gasto de energía
    F_EC_actual_t = (epsilon_t_val > 0.0 ? S_actual_t / epsilon_t_val : 0.0)
    F_EC_actual_t = max(0.0, F_EC_actual_t)

    E_Exp_actual_t = E_P_t * F_EC_actual_t

    # 2.6 Dinámica Erlang del DRE
    dL = zeros(N_delay)
    if tau_D > 0.0
        flow_rate_factor = N_delay / tau_D
        dL[1] = flow_rate_factor * (X_DRE_t - L[1])
        for i in 2:N_delay
            dL[i] = flow_rate_factor * (L[i-1] - L[i])
        end
    else
        dL[1] = (X_DRE_t - L[1]) * 1e9
        for i in 2:N_delay
            dL[i] = (L[i-1] - L[i]) * 1e9
        end
    end

    for i in 1:N_delay
        du[i] = dL[i]
    end

    # 2.7 Dinámica de CMS
    du[N_delay + 1] = EnergyBudget_base - E_Exp_actual_t

    # 2.8 Bucles macro de inversión y capacidad
    target_GP = F_EC_actual_t * (1.0 + reserve_ratio)

    dIS_dt = (target_GP - GP - IS) / tau_signal
    dID_dt = (IS - ID) / tau_decision
    dGP_dt = ID / tau_GP

    du[N_delay + 2] = dGP_dt
    du[N_delay + 3] = dIS_dt
    du[N_delay + 4] = dID_dt

    # 2.9 Demanda suavizada Q (para seguridad y precio)
    du[N_delay + 5] = (F_EC_actual_t - Q) / tau_Q

    return nothing
end

##############################################################################
# 3. Condiciones iniciales para el modelo acoplado
##############################################################################

function initial_state_full(p)
    N_delay = Int(p.N_delay)
    u0 = zeros(N_delay + 5)

    # L[i] = 0 al inicio, CMS = 0
    # Parque inicial consistente con demanda base y reserva objetivo
    F_EC_base = p.S_base / p.epsilon_0
    GP0 = F_EC_base * (1.0 + p.reserve_ratio)

    u0[N_delay + 1] = 0.0          # CMS
    u0[N_delay + 2] = GP0          # GP
    u0[N_delay + 3] = 0.0          # IS
    u0[N_delay + 4] = 0.0          # ID
    u0[N_delay + 5] = F_EC_base    # Q

    return u0
end

##############################################################################
# 4. Reconstrucción de series (micro + macro) a partir de la solución
##############################################################################

function SolSDARE_full(sol_ode, p)

    N_delay = Int(p.N_delay)

    L_states_sol = sol_ode[1:N_delay, :]
    CMS_series   = sol_ode[N_delay + 1, :]
    GP_series    = sol_ode[N_delay + 2, :]
    IS_series    = sol_ode[N_delay + 3, :]
    ID_series    = sol_ode[N_delay + 4, :]
    Q_series     = sol_ode[N_delay + 5, :]

    DRE_V_series = L_states_sol[N_delay, :]

    nT = length(sol_ode.t)

    S_series      = zeros(nT)
    F_EC_series   = zeros(nT)
    E_Exp_series  = zeros(nT)
    U_CUW_series  = zeros(nT)
    E_P_series    = zeros(nT)
    epsilon_series = zeros(nT)
    security_index_series = zeros(nT)

    for i in 1:nT
        t   = sol_ode.t[i]
        CMS = CMS_series[i]
        DRE = DRE_V_series[i]
        GP  = GP_series[i]
        Q   = Q_series[i]

        I_E = p.M_IE * (t >= p.t_IE ? 1.0 : 0.0)
        ε   = p.epsilon_0 + I_E

        Tax_val = p.P_T * (t >= p.t_T ? 1.0 : 0.0)

        security_index = if Q > 1e-6
            (GP - Q) / Q
        else
            p.reserve_ratio
        end

        price_sec_factor = 1.0 + p.k_price_security * (p.reserve_ratio - security_index)
        price_sec_factor = max(0.1, price_sec_factor)

        E_P = p.P_E_base * (1.0 + Tax_val) * price_sec_factor
        price_dev = (E_P / p.P_E_base) - 1.0

        S_rebound = p.S_base * (1.0 + DRE)
        S_pol     = S_rebound * (1.0 + p.eta_P * price_dev)
        S_pol     = max(0.0, S_pol)

        cms_eff = (p.EnergyBudget_base != 0.0) ?
            (p.eta_S_CMS * (CMS / p.EnergyBudget_base)) : 0.0

        S_act = S_pol * (1.0 + cms_eff)
        S_act = max(0.0, S_act)

        F_EC = (ε > 0.0 ? S_act / ε : 0.0)
        F_EC = max(0.0, F_EC)

        E_Exp = E_P * F_EC
        U_CUW = (S_act > 0.0 ? E_Exp / S_act : NaN)

        S_series[i]       = S_act
        F_EC_series[i]    = F_EC
        E_Exp_series[i]   = E_Exp
        U_CUW_series[i]   = U_CUW
        E_P_series[i]     = E_P
        epsilon_series[i] = ε
        security_index_series[i] = security_index
    end

    return S_series, F_EC_series, E_Exp_series, U_CUW_series,
           E_P_series, epsilon_series, DRE_V_series, CMS_series,
           GP_series, IS_series, ID_series, Q_series, security_index_series
end

##############################################################################
# 5. Ejemplo de simulación con el modelo completo
##############################################################################

u0_full   = initial_state_full(p_full)
tspan_full = (0.0, 12.0)
times_full = range(tspan_full[1], tspan_full[2], step = 0.01)

prob_full = ODEProblem(energy_rebound_model_full!, u0_full, tspan_full, p_full)
sol_full  = solve(prob_full, Tsit5(), reltol = 1e-8, abstol = 1e-8, saveat = times_full)

S_full, F_EC_full, E_Exp_full, U_CUW_full,
E_P_full, epsilon_full, DRE_full, CMS_full,
GP_full, IS_full, ID_full, Q_full, SEC_full =
    SolSDARE_full(sol_full, p_full)

##############################################################################
# Gráfico macro usando el modelo acoplado full (bucle cerrado)
##############################################################################

# Reserva efectiva = capacidad − demanda suavizada
GR_full = GP_full .- Q_full     # si quieres usar la demanda no suavizada, cambia Q_full por F_EC_full

# Colores consistentes con las otras figuras
color_GP  = "#264653"   # azul petróleo
color_GR  = "#1D3557"   # azul oscuro
color_SEC = "#3B0910"   # rojo vino oscuro

opacity_macro = 0.35

tr_GP = PlotlyJS.scatter(
    x = sol_full.t,
    y = GP_full,
    mode = "lines",
    name = "Generation Park (capacity)",
    line = attr(color = color_GP, width = 2),
    fill = "tozeroy",
    fillcolor = rgba(color_GP, opacity_macro)
)

tr_GR = PlotlyJS.scatter(
    x = sol_full.t,
    y = GR_full,
    mode = "lines",
    name = "Generation Reserve (GP − demand)",
    line = attr(color = color_GR, width = 2),
    fill = "tozeroy",
    fillcolor = rgba(color_GR, opacity_macro)
)

tr_SEC = PlotlyJS.scatter(
    x = sol_full.t,
    y = SEC_full,
    mode = "lines",
    name = "Security index (Reserve / Demand)",
    yaxis = "y2",
    line = attr(color = color_SEC, width = 3),
    fill = "tozeroy",
    fillcolor = rgba(color_SEC, 0.20)
)

lyt_macro = Layout(
    title = "Generation Park, Reserve and Security (closed macro loop)",
    height = 500,
    width  = 900,
    paper_bgcolor = "white",
    plot_bgcolor  = "white",
    xaxis = attr(
        title = "Time (months)",
        showgrid = true,
        gridcolor = "lightgray"
    ),
    yaxis = attr(
        title = "Capacity [p.u.]",
        zeroline = true,
        showline = true,
        linecolor = "black"
    ),
    yaxis2 = attr(
        title = "Security index",
        overlaying = "y",
        side = "right",
        range = [0.13, 0.165],
        zeroline = true,
        showline = true,
        linecolor = "black"
    ),
    legend = attr(
        orientation = "h",
        x = 0.5, y = -0.15,
        xanchor = "center", yanchor = "center"
    )
)

fig_macro = Plot([tr_GP, tr_GR, tr_SEC], lyt_macro)
display(fig_macro)
savefig(fig_macro, "Fig_Security_Index.pdf"; width=900, height=500)
savefig(fig_macro, "Fig_Security_Index.png"; width=900, height=500)



##############################################################################
# Energy Equity Index y Energy Sustainability Index
##############################################################################

# Series de tiempo del modelo macro acoplado
times = sol_full.t
nT    = length(times)

############################
# Energy Equity Index
############################

# Índice de equidad: combina costo unitario y capacidad de pago (CMS)
U_CUW_base   = p_full.P_E_base / p_full.epsilon_0
Equity_index = similar(U_CUW_full)

α_equity = 0.3                    # peso del efecto de los CMS en la equidad

for i in 1:nT
    U = U_CUW_full[i]
    CMS_i = CMS_full[i]

    if isfinite(U) && U > 0
        factor_costo = U_CUW_base / U
        factor_acceso = 1 + α_equity * (CMS_i / p_full.EnergyBudget_base)
        Equity_index[i] = max(0.0, factor_costo * factor_acceso)
    else
        Equity_index[i] = NaN
    end
end


# Colores consistentes con el gráfico de Security Index
color_main   = "#264653"   # azul petróleo
color_fill   = "#1D3557"   # azul oscuro
color_index  = "#3B0910"   # rojo vino oscuro
opacity_idx  = 0.35

tr_price_eq = PlotlyJS.scatter(
    x = times,
    y = E_P_full,
    mode = "lines",
    name = "Energy Price",
    line = attr(color = color_main, width = 2),
    fill = "tozeroy",
    fillcolor = rgba(color_main, opacity_idx)
)

tr_cms_eq = PlotlyJS.scatter(
    x = times,
    y = CMS_full,
    mode = "lines",
    name = "Cumulative Monetary Savings",
    line = attr(color = color_fill, width = 2),
    fill = "tozeroy",
    fillcolor = rgba(color_fill, opacity_idx)
)

tr_equity_idx = PlotlyJS.scatter(
    x = times,
    y = Equity_index,
    mode = "lines",
    name = "Energy Equity Index",
    yaxis = "y2",
    line = attr(color = color_index, width = 3),
    fill = "tozeroy",
    fillcolor = rgba(color_index, 0.20)
)

lyt_equity = Layout(
    title = "Energy Equity Index and main drivers",
    height = 500,
    width  = 900,
    paper_bgcolor = "white",
    plot_bgcolor  = "white",
    xaxis = attr(
        title = "Time (months)",
        showgrid = true,
        gridcolor = "lightgray"
    ),
    yaxis = attr(
        title = "Energy Price and CMS",
        zeroline = true,
        showline = true,
        linecolor = "black"
    ),
    yaxis2 = attr(
        title = "Equity Index",
        overlaying = "y",
        side = "right",
        zeroline = true,
        showline = true,
        linecolor = "black"
    ),
    legend = attr(
        orientation = "h",
        x = 0.5, y = -0.15,
        xanchor = "center", yanchor = "center"
    )
)

fig_equity = Plot([tr_price_eq, tr_cms_eq, tr_equity_idx], lyt_equity)
display(fig_equity)
savefig(fig_equity, "Fig_Equity_Index.pdf"; width = 900, height = 500)
savefig(fig_equity, "Fig_Equity_Index.png"; width = 900, height = 500)

############################
# Energy Sustainability Index
############################

# Índice de sostenibilidad según el bucle macro:
# depende de Generation Park y de la relación capacidad demanda
Sust_index = similar(GP_full)

for i in 1:nT
    if Q_full[i] > 1e-6
        Sust_index[i] = GP_full[i] / Q_full[i]
    else
        Sust_index[i] = NaN
    end
end

tr_gp_sust = PlotlyJS.scatter(
    x = times,
    y = GP_full,
    mode = "lines",
    name = "Generation Park",
    line = attr(color = color_main, width = 2),
    fill = "tozeroy",
    fillcolor = rgba(color_main, opacity_idx)
)

tr_eff_sust = PlotlyJS.scatter(
    x = times,
    y = epsilon_full,
    mode = "lines",
    name = "Efficiency",
    line = attr(color = color_fill, width = 2),
    fill = "tozeroy",
    fillcolor = rgba(color_fill, opacity_idx)
)

tr_sust_idx = PlotlyJS.scatter(
    x = times,
    y = Sust_index,
    mode = "lines",
    name = "Energy Sustainability Index",
    yaxis = "y2",
    line = attr(color = color_index, width = 3),
    fill = "tozeroy",
    fillcolor = rgba(color_index, 0.20)
)

lyt_sust = Layout(
    title = "Energy Sustainability Index and main drivers",
    height = 500,
    width  = 900,
    paper_bgcolor = "white",
    plot_bgcolor  = "white",
    xaxis = attr(
        title = "Time (months)",
        showgrid = true,
        gridcolor = "lightgray"
    ),
    yaxis = attr(
        title = "Generation Park and Efficiency",
        zeroline = true,
        showline = true,
        linecolor = "black"
    ),
    yaxis2 = attr(
        title = "Sustainability Index",
        overlaying = "y",
        side = "right",
        range = [1.10, 1.20],
        zeroline = true,
        showline = true,
        linecolor = "black"
    ),
    legend = attr(
        orientation = "h",
        x = 0.5, y = -0.15,
        xanchor = "center", yanchor = "center"
    )
)

fig_sust = Plot([tr_gp_sust, tr_eff_sust, tr_sust_idx], lyt_sust)
display(fig_sust)
savefig(fig_sust, "Fig_Sustainability_Index.pdf"; width = 900, height = 500)
savefig(fig_sust, "Fig_Sustainability_Index.png"; width = 900, height = 500)
