
import numpy as np
import matplotlib.pyplot as plt


# Link lengths (cm), synthesized for a 30x30 cm build envelope

A_B = 7.0    # bracket link: fixed pivot A -> moving joint B
B_C = 6.6    # leg segment: joint B -> stay attachment C
C_D = 12.0   # drag stay: joint C -> fixed pivot D
A_D = 15.5   # ground link (frame): fixed pivot A -> fixed pivot D
B_F = 11.5   # leg extension: B -> axle end F
R = 3.5      # wheel radius at F

A = np.array([0.0, 0.0])
D = np.array([A_D, 0.0])


def solve_position(t_deg, C_prev=None):
   
    theta2 = np.deg2rad(-90 + t_deg)
    B = A + A_B * np.array([np.cos(theta2), np.sin(theta2)])
    F = A + (A_B + B_F) * np.array([np.cos(theta2), np.sin(theta2)])

    d = np.linalg.norm(D - B)
    if not (abs(B_C - C_D) <= d <= (B_C + C_D)):
        return B, F, None, None, False

    a = (B_C**2 - C_D**2 + d**2) / (2 * d)
    h = np.sqrt(max(B_C**2 - a**2, 0))
    P = B + a * (D - B) / d
    perp = np.array([-(D - B)[1], (D - B)[0]]) / d
    C1, C2 = P + h * perp, P - h * perp

    if C_prev is None:
        # at the start, pick the branch matching the photo's layout
        C = C1 if C1[1] > C2[1] else C2
    else:
        # afterwards, stay on the same branch by continuity
        C = C1 if np.linalg.norm(C1 - C_prev) < np.linalg.norm(C2 - C_prev) else C2

    v1, v2 = B - C, D - C
    mu = np.degrees(np.arccos(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))))
    return B, F, C, mu, True


def run_sweep(n_steps=361):
    t_vals = np.linspace(0, 90, n_steps)
    Bs, Fs, Cs, mus, valids = [], [], [], [], []
    C_prev = None
    for t in t_vals:
        B, F, C, mu, valid = solve_position(t, C_prev)
        Bs.append(B); Fs.append(F); Cs.append(C); mus.append(mu); valids.append(valid)
        if valid:
            C_prev = C
    return t_vals, np.array(Bs), np.array(Fs), Cs, mus, valids


def diagnostics(t_vals, Bs, Fs, Cs, mus, valids):
    print(f"All positions valid (no toggle): {all(valids)}")
    mu_clean = [m for m in mus if m is not None]
    print(f"Transmission angle range: {min(mu_clean):.1f} to {max(mu_clean):.1f} deg")

    pts = [A, D]
    for B, F, C in zip(Bs, Fs, Cs):
        if C is not None:
            pts += [B, F, C, F + np.array([R, R]), F - np.array([R, R])]
    pts = np.array(pts)
    w = pts[:, 0].max() - pts[:, 0].min()
    h = pts[:, 1].max() - pts[:, 1].min()
    print(f"Bounding box: {w:.2f} x {h:.2f} cm  (30x30 margin: {30-w:.2f} x {30-h:.2f})")
    return w, h


def plot_results(t_vals, Bs, Fs, Cs, mus, save_path=None):
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.5))

    ax = axs[0]
    idxs = [0, len(t_vals) // 2, -1]
    labels = ["Extended (0 deg)", "Mid (45 deg)", "Retracted (90 deg)"]
    colors = ["#D9491F", "#E8A63B", "#5F5E5A"]
    for idx, label, color in zip(idxs, labels, colors):
        B, F, C = Bs[idx], Fs[idx], Cs[idx]
        ax.plot([A[0], B[0]], [A[1], B[1]], "-o", color=color, label=label)
        ax.plot([B[0], F[0]], [B[1], F[1]], "-o", color=color)
        ax.plot([C[0], D[0]], [C[1], D[1]], "--", color=color)
        th_c = np.linspace(0, 2 * np.pi, 50)
        ax.plot(F[0] + R * np.cos(th_c), F[1] + R * np.sin(th_c), "-", color=color)
    ax.plot(*A, "ks"); ax.plot(*D, "ks")
    ax.set_aspect("equal"); ax.legend(fontsize=8)
    ax.set_title("Mechanism positions")
    ax.set_xlabel("x (cm)"); ax.set_ylabel("y (cm)"); ax.grid(alpha=0.3)

    ax2 = axs[1]
    ax2.plot(t_vals, mus, color="#D9491F")
    ax2.axhline(40, color="gray", ls=":"); ax2.axhline(140, color="gray", ls=":")
    ax2.set_xlabel("Leg swing (deg)"); ax2.set_ylabel("Transmission angle (deg)")
    ax2.set_title("Transmission angle across sweep"); ax2.grid(alpha=0.3)

    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=140)
        print(f"saved plot to {save_path}")
    else:
        plt.show()


if __name__ == "__main__":
    t_vals, Bs, Fs, Cs, mus, valids = run_sweep()
    diagnostics(t_vals, Bs, Fs, Cs, mus, valids)
    plot_results(t_vals, Bs, Fs, Cs, mus, save_path="mechanism_check.png")