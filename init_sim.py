import numpy as np
import rebound
from scipy.optimize import fsolve
import os

SYSTEM_PARAMS = {
    "simulation": {"G": 1.0,         "m1": 10.0,        "m2": 1.0,         "R": 10.0},
    "simulation_cmrm1e_3": {"G": 1.0,         "m1": 24.959,        "m2": 1.0,         "R": 100},
    "simulation_cmrp1e_3": {"G": 1.0,         "m1": 24.961,        "m2": 1.0,         "R": 100},
    "earth_moon": {"G": 6.67430e-11, "m1": 5.97219e24,  "m2": 7.342e22,    "R": 3.844e8},
    "sun_earth":  {"G": 6.67430e-11, "m1": 1.98847e30,  "m2": 5.97219e24,  "R": 1.495978707e11},
    "salacia_actaea": {"G": 6.67430e-11, "m1": 4.7e20,    "m2": 2.1e19,    "R": 5.7e6},
}

# Module-level globals populated by set_system()
SYSTEM = None
G = m1 = m2 = R = r1 = r2 = Ω = α = β = lp = base_sim = None


def force(coord: tuple, mass_ratios=None) -> tuple:
    """Gives the force at a point (x, y)."""
    x, y = coord
    a, b = (α, β) if mass_ratios is None else mass_ratios
    Ω2 = np.dot(Ω, Ω)
    fx = Ω2 * (x - (b*(x + a*R)*R**3)/((x + a*R)**2 + y**2)**(3/2) - (a*(x - b*R)*R**3)/((x - b*R)**2 + y**2)**(3/2))
    fy = Ω2 * (y - (b*y*R**3)/((x + a*R)**2 + y**2)**(3/2) - (a*y*R**3)/((x - b*R)**2 + y**2)**(3/2))
    return fx, fy


def find_lagrange_point(guess: tuple, mass_ratios=None) -> tuple:
    """Finds the Lagrange point in dimensionless units for full double precision."""
    a, b = (α, β) if mass_ratios is None else mass_ratios

    def force_dimless(u):
        ux, uy = u
        r1_3 = ((ux + a)**2 + uy**2)**1.5
        r2_3 = ((ux - b)**2 + uy**2)**1.5
        fx = ux - b * (ux + a) / r1_3 - a * (ux - b) / r2_3
        fy = uy - b * uy / r1_3 - a * uy / r2_3
        return fx, fy

    ux, uy = fsolve(force_dimless, (guess[0] / R, guess[1] / R), xtol=1e-14)
    return (ux * R, uy * R)


def set_system(system_name: str = "simulation"):
    """Configure all module-level constants, Lagrange points, and base_sim for the chosen system."""
    global SYSTEM, G, m1, m2, R, r1, r2, Ω, α, β, lp, base_sim

    if system_name not in SYSTEM_PARAMS:
        raise ValueError(f"Unknown system '{system_name}'. Choose from: {list(SYSTEM_PARAMS)}")

    SYSTEM = system_name
    params = SYSTEM_PARAMS[SYSTEM]
    G, m1, m2, R = params["G"], params["m1"], params["m2"], params["R"]

    _r1 = np.array([-R/2, 0.0])
    _r2 = np.array([R/2, 0.0])
    r_com = (m1*_r1 + m2*_r2) / (m1 + m2)
    r1 = _r1 - r_com
    r2 = _r2 - r_com

    Ω = np.sqrt(G * (m1 + m2) / R**3)
    α = m2 / (m1 + m2)
    β = m1 / (m1 + m2)

    os.makedirs("data", exist_ok=True)
    lp_path = f"data/lagrange_points_{SYSTEM}.npy"
    sim_path = f"data/initial_state_{SYSTEM}.bin"

    if os.path.exists(lp_path):
        lp = np.load(lp_path)
    else:
        r_hill = R * (α / 3)**(1/3)
        lp = np.array([
            find_lagrange_point((β*R - r_hill, 0)),              # L1
            find_lagrange_point((β*R + r_hill, 0)),              # L2
            find_lagrange_point((-R, 0)),                        # L3
            find_lagrange_point(((β - 0.5)*R,  np.sqrt(3)*R/2)), # L4
            find_lagrange_point(((β - 0.5)*R, -np.sqrt(3)*R/2)), # L5
        ])
        np.save(lp_path, lp)

    if os.path.exists(sim_path):
        base_sim = rebound.Simulation(sim_path)
    else:
        base_sim = rebound.Simulation()
        base_sim.G = G
        p1 = rebound.Particle(m=m1, x=r1[0], y=r1[1], z=0, vx=0, vy=Ω*r1[0], vz=0)
        p2 = rebound.Particle(m=m2, x=r2[0], y=r2[1], z=0, vx=0, vy=Ω*r2[0], vz=0)
        base_sim.add(p1)
        base_sim.add(p2)
        base_sim.move_to_com()
        base_sim.N_active = 2
        base_sim.save_to_file(sim_path)


def create_sim_for_lp(lp_idx: int, dx: float = 0.0, dy: float = 0.0) -> rebound.Simulation:
    """Returns a fresh simulation with the test particle at rest in the co-rotating frame."""
    sim = base_sim.copy()
    x, y = lp[lp_idx]
    xp, yp = x + dx, y + dy
    sim.add(m=0, x=xp, y=yp, z=0, vx=-yp * Ω, vy=xp * Ω, vz=0)
    return sim


# Initialize default system on import
set_system("simulation")