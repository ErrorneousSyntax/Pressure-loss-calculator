'''
Parameterised pressure loss calculator
'''
import math
# Dictionary of absolute roughness in m
material_dic={
    "commercial_steel": 4.5e-5,
    "cast_iron": 2.6e-4,
    "galvanized_steel": 1.5e-4,
    "asphalted_cast_iron": 1.2e-4,
    "concrete": 3.0e-4,
    "aluminium": 1.5e-6
}

# Minnr loss coefficients K (dimensionless)
k_dic = {
    # Bends
    "elbow_90":           0.9,
    "elbow_45":           0.4,
    "elbow_180":          2.2,
    "bend_long_90":       0.6,   # long radius

    # Contractions / Expansions (sudden)
    "contraction_sudden": 0.5,
    "expansion_sudden":   1.0,   # Borda-Carnot, assumes full loss
}


#Fluid  properties
density=1000
viscosity=0.001
Q_total=0.01



# friction factor setup
f_new=0
f=0
iter=0



# Helper functions
def get_roughness(pipe_material):
    if pipe_material in material_dic:
        return material_dic[pipe_material]
    else:
        raise ValueError("No material found")

def get_area(d):
    return math.pi*d**2/4

def get_velocity(flow_rate,diameter):
    return flow_rate/get_area(diameter)

def get_reynolds(density,viscosity,flow_rate,diameter):
    u=get_velocity(flow_rate,diameter)
    return density*u*diameter/viscosity

def get_friction_factor(re,roughness,diameter,tolerance=0.001, max_iter=50):
    rel_roughness = roughness/diameter
    if re < 2000:
        return 64/re

    else:
        # Using newton-raphson
        f=0.02 #initial guess

        for i in range(max_iter):
            sqrt_f = math.sqrt(f)
            A = rel_roughness / 3.7 + 2.51 / (re * sqrt_f)

            # g(f): Colebrook eqn
            g = 1 / sqrt_f + 2.0 * math.log10(A)

            # g'(f): analytical derivative
            dA_df = -2.51 / (2 * re * f * sqrt_f)  # dA/df
            dg_df = -1 / (2 * f * sqrt_f) + (2.0 / (math.log(10) * A)) * dA_df #chain rule

            # Newton-Raphson step
            f_new = f - g / dg_df
            if abs((f_new - f) / f) < tolerance: #relative tolerance
                return f_new

            f = f_new

        raise RuntimeError("NR did not converge")





# Solvers
def friction_pressure_loss(Q, density, viscosity, length, diameter, material, K=0):
    """
    Darcy-Weisbach pressure loss in Pa
    """
    roughness= get_roughness(material)
    velocity = get_velocity(Q,diameter)
    re= get_reynolds(density,viscosity,Q,diameter)
    f = get_friction_factor(re, roughness, diameter)

    delta_p = f * (length / diameter) * (density * velocity**2 / 2)

    minor = K * (density*velocity**2/2)

    return delta_p+minor

def branch_pressure_loss(Q,branch,density,viscosity):
    return friction_pressure_loss(Q,
                                  density,
                                  viscosity,
                                  branch["length"],
                                  branch["diameter"],
                                  branch["material"],
                                  branch["K"])


def inlet_header_loss(i, Q, header):
    loss = 0
    flow = sum(Q)

    for j in range(i):
        loss += friction_pressure_loss(
            flow,
            density,
            viscosity,
            header["lengths"][j],
            header["diameter"],
            header["material"],
        )
        flow -= Q[j]

    return loss

def outlet_header_loss(i, Q, header):
    loss = 0
    flow = Q[i]

    for j in range(i, len(Q)-1):
        flow += Q[j+1]
        loss += friction_pressure_loss(
            flow,
            density,
            viscosity,
            header["lengths"][j],
            header["diameter"],
            header["material"],
        )

    return loss


def solve_parallel(Q_total, branches, density, viscosity, header_in, header_out, tol=0.001, max_iter=100):
    itera = 0

    n = len(branches)

    # initial guess proportional to pipe area
    areas = [get_area(b["diameter"]) for b in branches]
    A_sum = sum(areas)
    Q = [Q_total * A / A_sum for A in areas]

    for _ in range(max_iter):
        itera+=1
        #Initial calculation of pressure drop
        dP = [
            inlet_header_loss(i, Q, header_in)
            + branch_pressure_loss(Q[i], branches[i], density, viscosity)
            + outlet_header_loss(i, Q, header_out)
            for i in range(n)
        ]

        dP_avg = sum(dP)/n #The pressure we should try to match to

        # residual
        error = max(abs(dp - dP_avg) / dP_avg for dp in dP)  #How far off the max difference is

        if error < tol:
            return Q, dP_avg, itera

        #P is proportional to Q^2
        Q = [Q[i] * math.sqrt(dP_avg / dP[i]) for i in range(n)]

        #enforce continuity
        scale = Q_total / sum(Q)
        Q = [q*scale for q in Q]

    raise RuntimeError("Parallel solver did not converge")

# Problem definition
branch1 = {
    "length": 1167e-3, "diameter": 6e-3, "material": "aluminium", "K": 0.9*2+2.2*2}

branch2 = {
    "length": 1167e-3, "diameter": 6e-3, "material": "aluminium", "K": 0.9*2+2.2*2}

branch3 = {
    "length": 1167e-3, "diameter":6e-3, "material": "aluminium", "K": 0.9*2+2.2*2}

branch4 = {
    "length": 1167e-3, "diameter": 6e-3, "material": "aluminium", "K": 0.9*2+2.2*2}

header_in = {
    "lengths": [50e-3,50e-3,50e-3,50e-3],
    "diameter": 6e-3,
    "material": "aluminium",
}

header_out = {
    "lengths": [50e-3,50e-3,50e-3,50e-3],
    "diameter": 6e-3,
    "material": "aluminium",
}

branches=[branch1,branch2,branch3,branch4]

print(solve_parallel(0.012/density, branches, density, viscosity, header_in, header_out))
