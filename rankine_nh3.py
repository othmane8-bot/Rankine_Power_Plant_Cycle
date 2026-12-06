#!/usr/bin/env python3
"""
Cycle de Rankine à l'ammoniac (type OTEC) : reproduction en Python de la
simulation DWSIM (Peng-Robinson) et comparaison des résultats.

Bibliothèque thermodynamique : CoolProp
  - "PR::Ammonia"   -> équation d'état Peng-Robinson (comme DWSIM)
  - "HEOS::Ammonia" -> équation de Helmholtz de référence (plus précise)

Règle importante : chaque backend est utilisé SEUL pour un cycle complet
(les références d'enthalpie/entropie de PR et HEOS ne sont pas comparables).
Unités internes : SI (Pa, K, J/kg, W).
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import CoolProp.CoolProp as CP

# --------------------------------------------------------------------------
# Constantes et conversions
# --------------------------------------------------------------------------
ATM = 101325.0            # Pa
KCALH_TO_KW = 1.163e-3    # 1 kcal/h = 1.163e-3 kW
T0 = 273.15
ETA_PUMP = 0.75   # hypothèse (non donnée dans le PDF) : voir eta_pompe_calib

OUT = os.path.dirname(os.path.abspath(__file__))

# --------------------------------------------------------------------------
# Données DWSIM (PDF) - converties en SI dès la lecture
# --------------------------------------------------------------------------
DWSIM = {
    "T1": 20.0, "T2": 9.99996, "T3": 9.99996, "T4": 10.077,          # °C
    "P1": 8.43441, "P2": 6.05127,                                    # atm
    "x2": 0.9847,
    "m_nh3": 1000 / 1000,                                            # kg/s
    "E1_kW": 27695.64 * KCALH_TO_KW,
    "E4_kW": 444.33 * KCALH_TO_KW,
    "Ts_in": 25.0, "Ts_out": 23.4342, "m_surf": 180771 / 1000,       # °C, kg/s
    "Td_in": 5.0, "Td_out": 7.04328, "m_depth": 35356.4 / 1000,      # °C, kg/s
    "P_water": 1.0,                                                  # atm
}


def water_h(T_K, P_Pa=ATM):
    """Enthalpie de l'eau liquide (J/kg), CoolProp HEOS."""
    return CP.PropsSI("H", "T", T_K, "P", P_Pa, "HEOS::Water")


def water_T_from_h(h, P_Pa=ATM):
    """Température de l'eau (K) à partir de l'enthalpie."""
    return CP.PropsSI("T", "H", h, "P", P_Pa, "HEOS::Water")


def to_kW(m_kg_s, dh_J_kg):
    """Puissance en kW à partir d'un débit (kg/s) et d'un Δh (J/kg)."""
    return m_kg_s * dh_J_kg / 1000.0


def simulate(fluid, use_dwsim_pressures=True):
    """
    Simule le cycle pour un backend donné ("PR::Ammonia" ou "HEOS::Ammonia").

    Les pressions P1 et P2 de DWSIM sont imposées (pour comparer à armes
    égales). T1 et T2 sont alors celles données par le backend.
    Les rendements de turbine et de pompe sont déduits des états de sortie
    DWSIM (x2 = 0.9847 ; T4 = 10.077 °C), car le PDF ne les donne pas.
    """
    d = DWSIM
    m = d["m_nh3"]
    P1, P2 = d["P1"] * ATM, d["P2"] * ATM

    # --- État 1 : vapeur saturée à P1 ---
    T1 = CP.PropsSI("T", "P", P1, "Q", 1, fluid)
    h1 = CP.PropsSI("H", "P", P1, "Q", 1, fluid)
    s1 = CP.PropsSI("S", "P", P1, "Q", 1, fluid)

    # --- Turbine 1 -> 2 ---
    hL2 = CP.PropsSI("H", "P", P2, "Q", 0, fluid)
    hV2 = CP.PropsSI("H", "P", P2, "Q", 1, fluid)
    sL2 = CP.PropsSI("S", "P", P2, "Q", 0, fluid)
    sV2 = CP.PropsSI("S", "P", P2, "Q", 1, fluid)
    T2 = CP.PropsSI("T", "P", P2, "Q", 0, fluid)          # T de saturation
    # détente isentropique (calcul manuel diphasique)
    xs = (s1 - sL2) / (sV2 - sL2)
    h2s = hL2 + xs * (hV2 - hL2)
    # état réel : (P2, x = 0.9847) imposé par DWSIM
    h2 = hL2 + d["x2"] * (hV2 - hL2)
    eta_t = (h1 - h2) / (h1 - h2s)
    W_t = to_kW(m, h1 - h2)

    # --- Condenseur 2 -> 3 : liquide saturé à P2 ---
    h3 = hL2
    s3 = sL2
    Q_cond = to_kW(m, h2 - h3)

    # --- Pompe 3 -> 4 ---
    h4s = CP.PropsSI("H", "P", P1, "S", s3, fluid)
    w_s = to_kW(m, h4s - h3)                  # travail isentropique (kW)
    eta_p_calib = w_s / d["E4_kW"]            # rendement qui redonne E4 (DWSIM)
    eta_p = ETA_PUMP                          # hypothèse commune aux 2 backends
    W_p = w_s / eta_p
    h4 = h3 + (h4s - h3) / eta_p              # pompe adiabatique
    T4 = CP.PropsSI("T", "P", P1, "H", h4, fluid) - T0

    # --- Évaporateur 4 -> 1A ---
    Q_evap = to_kW(m, h1 - h4)

    # --- Eaux (propriétés de l'eau : CoolProp HEOS) ---
    Pw = d["P_water"] * ATM
    h_d_out = water_h(d["Td_in"] + T0, Pw) + Q_cond * 1000 / d["m_depth"]
    Td_out = water_T_from_h(h_d_out, Pw) - T0
    h_s_out = water_h(d["Ts_in"] + T0, Pw) - Q_evap * 1000 / d["m_surf"]
    Ts_out = water_T_from_h(h_s_out, Pw) - T0

    # --- Bilan global ---
    W_net = W_t - W_p
    eta_th = W_net / Q_evap
    closure = Q_evap - Q_cond - W_net          # doit être ~ 0 si h4 cohérent
    carnot = 1 - (d["Td_in"] + T0) / (d["Ts_in"] + T0)

    # Vérifications de cohérence
    assert 0 < eta_t < 1, f"{fluid}: rendement turbine hors plage ({eta_t})"
    assert 0 < eta_p_calib < 1, f"{fluid}: rendement pompe calibré hors plage ({eta_p_calib})"
    assert 20 < W_t < 50, f"{fluid}: W_turbine anormal ({W_t} kW)"
    assert 0.1 < W_p < 2.0, f"{fluid}: W_pompe anormal ({W_p} kW)"
    assert abs(closure) < 1e-6 * Q_evap + 1e-6, "bilan d'énergie non fermé"

    return {
        "fluid": fluid,
        "T1": T1 - T0, "T2": T2 - T0, "T3": T2 - T0, "T4": T4, "eta_pompe_calib": eta_p_calib,
        "P1_atm": P1 / ATM, "P2_atm": P2 / ATM,
        "x2": d["x2"], "h1": h1, "h2": h2, "h2s": h2s, "h3": h3, "h4": h4,
        "s1": s1, "s3": s3,
        "eta_turbine": eta_t, "eta_pompe": eta_p,
        "W_turbine_kW": W_t, "W_pompe_kW": W_p, "W_net_kW": W_net,
        "Q_evap_kW": Q_evap, "Q_cond_kW": Q_cond,
        "Ts_out": Ts_out, "Td_out": Td_out,
        "eta_th": eta_th, "eta_carnot": carnot, "closure_kW": closure,
    }


def simulate_free(fluid, T_hot=20.0, T_cold=10.0, eta_t=None, eta_p=None):
    """
    Variante « prédictive » (sans données de sortie DWSIM) :
    P1 = Psat(T_hot), P2 = Psat(T_cold), rendements imposés.
    Si eta_t / eta_p sont None, ceux de la simulation DWSIM sont utilisés.
    """
    ref = simulate(fluid)
    eta_t = ref["eta_turbine"] if eta_t is None else eta_t
    eta_p = ref["eta_pompe"] if eta_p is None else eta_p
    m = DWSIM["m_nh3"]
    P1 = CP.PropsSI("P", "T", T_hot + T0, "Q", 1, fluid)
    P2 = CP.PropsSI("P", "T", T_cold + T0, "Q", 1, fluid)
    h1 = CP.PropsSI("H", "P", P1, "Q", 1, fluid)
    s1 = CP.PropsSI("S", "P", P1, "Q", 1, fluid)
    hL2 = CP.PropsSI("H", "P", P2, "Q", 0, fluid)
    hV2 = CP.PropsSI("H", "P", P2, "Q", 1, fluid)
    sL2 = CP.PropsSI("S", "P", P2, "Q", 0, fluid)
    sV2 = CP.PropsSI("S", "P", P2, "Q", 1, fluid)
    xs = (s1 - sL2) / (sV2 - sL2)
    h2s = hL2 + xs * (hV2 - hL2)
    h2 = h1 - eta_t * (h1 - h2s)
    x2 = (h2 - hL2) / (hV2 - hL2)
    h4s = CP.PropsSI("H", "P", P1, "S", sL2, fluid)
    h4 = hL2 + (h4s - hL2) / eta_p
    W_t, W_p = to_kW(m, h1 - h2), to_kW(m, h4 - hL2)
    Q_e = to_kW(m, h1 - h4)
    return {"P1_atm": P1 / ATM, "P2_atm": P2 / ATM, "x2": x2,
            "W_net_kW": W_t - W_p, "eta_th": (W_t - W_p) / Q_e}


# --------------------------------------------------------------------------
# Comparaison DWSIM / Python
# --------------------------------------------------------------------------
def build_table(pr, he):
    d = DWSIM
    rows = [
        ("T1 (°C)", d["T1"], pr["T1"], he["T1"]),
        ("T2 (°C)", d["T2"], pr["T2"], he["T2"]),
        ("T3 (°C)", d["T3"], pr["T3"], he["T3"]),
        ("T4 (°C)", d["T4"], pr["T4"], he["T4"]),
        ("P1 imposée (atm)", d["P1"], pr["P1_atm"], he["P1_atm"]),
        ("P2 imposée (atm)", d["P2"], pr["P2_atm"], he["P2_atm"]),
        ("Fraction vapeur x2", d["x2"], pr["x2"], he["x2"]),
        ("Travail turbine E1 (kW)", d["E1_kW"], pr["W_turbine_kW"], he["W_turbine_kW"]),
        ("Travail pompe E4 (kW)", d["E4_kW"], pr["W_pompe_kW"], he["W_pompe_kW"]),
        ("T eau surface sortie (°C)", d["Ts_out"], pr["Ts_out"], he["Ts_out"]),
        ("T eau profonde sortie (°C)", d["Td_out"], pr["Td_out"], he["Td_out"]),
    ]
    df = pd.DataFrame(rows, columns=["Variable", "DWSIM", "Python_PR", "Python_HEOS"])
    for tag in ("PR", "HEOS"):
        df[f"Ecart_abs_{tag}"] = df[f"Python_{tag}"] - df["DWSIM"]
        df[f"Ecart_rel_{tag}_%"] = 100 * df[f"Ecart_abs_{tag}"] / df["DWSIM"]
    return df


def plot_ts_ph(pr):
    """Diagrammes T-s et P-h (backend PR)."""
    f = pr["fluid"]
    Ts = np.linspace(235.0, CP.PropsSI("Tcrit", f) - 2.0, 150)
    sL = [CP.PropsSI("S", "T", t, "Q", 0, f) for t in Ts]
    sV = [CP.PropsSI("S", "T", t, "Q", 1, f) for t in Ts]
    hL = [CP.PropsSI("H", "T", t, "Q", 0, f) for t in Ts]
    hV = [CP.PropsSI("H", "T", t, "Q", 1, f) for t in Ts]
    Ps = [CP.PropsSI("P", "T", t, "Q", 0, f) / 1e5 for t in Ts]

    P1, P2 = pr["P1_atm"] * ATM, pr["P2_atm"] * ATM
    T1, T2 = pr["T1"] + T0, pr["T2"] + T0
    s = {1: pr["s1"],
         2: CP.PropsSI("S", "P", P2, "Q", DWSIM["x2"], f),
         3: pr["s3"],
         4: CP.PropsSI("S", "P", P1, "T", pr["T4"] + T0, f)}
    T = {1: T1, 2: T2, 3: T2, 4: pr["T4"] + T0}
    h = {1: pr["h1"], 2: pr["h2"], 3: pr["h3"], 4: pr["h4"]}
    P = {1: P1 / 1e5, 2: P2 / 1e5, 3: P2 / 1e5, 4: P1 / 1e5}

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
    ax[0].plot(np.array(sL) / 1e3, Ts - T0, "k"); ax[0].plot(np.array(sV) / 1e3, Ts - T0, "k")
    order = [1, 2, 3, 4, 1]
    ax[0].plot([s[i] / 1e3 for i in order], [T[i] - T0 for i in order], "o-r")
    for i in (1, 2, 3, 4):
        ax[0].annotate(str(i), (s[i] / 1e3, T[i] - T0), textcoords="offset points", xytext=(6, 6))
    ax[0].set(xlabel="s (kJ/kg/K)", ylabel="T (°C)", title="Diagramme T-s (NH3, PR)", ylim=(-30, 60), xlim=(s[3] / 1e3 - 0.3, s[1] / 1e3 + 0.6))
    ax[0].grid(alpha=.3)

    ax[1].semilogy(np.array(hL) / 1e3, Ps, "k"); ax[1].semilogy(np.array(hV) / 1e3, Ps, "k")
    ax[1].plot([h[i] / 1e3 for i in order], [P[i] for i in order], "o-r")
    for i in (1, 2, 3, 4):
        ax[1].annotate(str(i), (h[i] / 1e3, P[i]), textcoords="offset points", xytext=(6, 6))
    ax[1].set(xlabel="h (kJ/kg)", ylabel="P (bar)", title="Diagramme P-h (NH3, PR)", ylim=(2, 30))
    ax[1].grid(alpha=.3, which="both")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "diagrammes_Ts_Ph.png"), dpi=150)
    plt.close(fig)


def plot_bars(df):
    sel = df[df["Variable"].str.contains("Travail|eau")].copy()
    x = np.arange(len(sel)); w = 0.27
    fig, ax = plt.subplots(figsize=(10, 4.5))
    ax.bar(x - w, sel["DWSIM"], w, label="DWSIM")
    ax.bar(x, sel["Python_PR"], w, label="Python (CoolProp PR)")
    ax.bar(x + w, sel["Python_HEOS"], w, label="Python (CoolProp HEOS)")
    ax.set_xticks(x); ax.set_xticklabels(sel["Variable"], rotation=20, ha="right")
    ax.set_title("Comparaison DWSIM vs Python"); ax.legend(); ax.grid(alpha=.3, axis="y")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "comparaison_barres.png"), dpi=150)
    plt.close(fig)


def main():
    pr = simulate("PR::Ammonia")
    he = simulate("HEOS::Ammonia")
    df = build_table(pr, he)
    df.to_csv(os.path.join(OUT, "comparaison.csv"), index=False, float_format="%.5f")

    pd.set_option("display.width", 200, "display.float_format", "{:.4f}".format)
    print(df.to_string(index=False))

    print("\n--- Résultats complémentaires ---")
    for tag, r in (("PR", pr), ("HEOS", he)):
        print(f"[{tag}] eta_turbine={r['eta_turbine']:.4f}  eta_pompe={r['eta_pompe']:.4f}  "
              f"Q_evap={r['Q_evap_kW']:.2f} kW  Q_cond={r['Q_cond_kW']:.2f} kW  "
              f"W_net={r['W_net_kW']:.3f} kW  eta_th={100*r['eta_th']:.3f} %  "
              f"(Carnot {100*r['eta_carnot']:.2f} %)  fermeture={r['closure_kW']:.2e} kW")

    # Q_evap / Q_cond issus de DWSIM (via les eaux) pour comparaison
    cp_w = CP.PropsSI("C", "T", 288.15, "P", ATM, "HEOS::Water") / 1000
    Qs = DWSIM["m_surf"] * cp_w * (DWSIM["Ts_in"] - DWSIM["Ts_out"])
    Qd = DWSIM["m_depth"] * cp_w * (DWSIM["Td_out"] - DWSIM["Td_in"])
    print(f"\nCharges déduites des eaux DWSIM : Q_evap≈{Qs:.1f} kW, Q_cond≈{Qd:.1f} kW")

    m_req = pr["Q_cond_kW"] * 1000 / (CP.PropsSI("C", "T", 281.15, "P", ATM, "HEOS::Water")
                                   * (DWSIM["Td_out"] - DWSIM["Td_in"]))
    print(f"Débit d'eau profonde nécessaire (PR, dT=2.04 K) : {m_req:.1f} kg/s "
          f"contre {DWSIM['m_depth']:.1f} kg/s dans DWSIM")

    free = simulate_free("PR::Ammonia")
    print(f"\nVariante prédictive PR (Psat(20°C)/Psat(10°C)) : P1={free['P1_atm']:.3f} atm, "
          f"P2={free['P2_atm']:.3f} atm, x2={free['x2']:.4f}, "
          f"W_net={free['W_net_kW']:.2f} kW, eta_th={100*free['eta_th']:.3f} %")

    plot_ts_ph(pr)
    plot_bars(df)
    print("\nFichiers : comparaison.csv, diagrammes_Ts_Ph.png, comparaison_barres.png")


if __name__ == "__main__":
    main()
