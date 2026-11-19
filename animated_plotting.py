import os
import os.path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import imageio.v2 as imageio
from scipy.special import gamma as scipy_gamma, gammaincc


def create_directories(save_dir):
    """Create necessary directories for saving plots and GIFs"""
    directories = [
        f"{save_dir}/scatter",
        f"{save_dir}/hist",
        f"{save_dir}/gif",
    ]
    
    for directory in directories:
        os.makedirs(directory, exist_ok=True)


VOL_PCRIT = 0.568910904587397184785763397846734505212216314432372653620
PCRIT = 0.000679087369829744220469326744094105320596648627735869652


def set_vars(mass, rscale, model, r1, rc, r_cut=None, r_decay=None, n=None):
    """
    Set variables for density profiles. If r_cut and r_decay are provided, uses Zemp cutoff.
    For Einasto, returns d as the seventh return value.
    """
    if model == "einasto":
        if n > 1.0:
            d = (
                3.0 * n
                - 1.0 / 3.0
                + 8.0 / (1215.0 * n)
                + 184.0 / (229635.0 * n**2)
                + 1048.0 / (31000725.0 * n**3)
                - 17557576.0 / (1242974068875.0 * n**4)
            )
        else:
            a1, a2, a3, a4 = -0.4977745, 2.894682, -2.369477, 1.852409
            d = (2.0 ** (-1.0 / 3.0) + a1 * n + a2 * n**2 + a3 * n**3 + a4 * n**4) ** (1.0 / n)
        bound = rscale * (15.0 / d) ** n
        return None, None, None, bound, None, None, d

    r200 = (mass / VOL_PCRIT) ** (1.0 / 3.0)
    c = r200 / rscale
    term = np.log(1.0 + c) - c / (1.0 + c)
    p0 = 200.0 * c**3 * PCRIT / (3.0 * term)
    ps = None
    rho_star = None
    delta = None

    if model == 'cored':
        p0_ps = (rscale + rscale * (r1 / rc)**2) / (r1 * (1 + r1 / rscale)**2)
        ps = p0
        p0 = p0_ps * ps

    if r_cut is not None and r_decay is not None and r_decay > 0:
        if model == "cored" and r_cut < r1:
            raise ValueError("For cored profile, r_cut cannot be smaller than r1.")
        rho_norm = ps if model == "cored" else p0
        rho_at_cut = rho_norm / ((r_cut / rscale) * (1 + (r_cut / rscale)) ** 2)
        # Zemp delta: δ = (r_cut/r_decay) - (γ + β*(r_cut/r_s)^α) / (1 + (r_cut/r_s)^α)
        # For NFW: gamma=1, alpha=1, beta=3
        gamma, alpha, beta_param = 1.0, 1.0, 3.0
        delta = (r_cut / r_decay) - (gamma + beta_param * (r_cut / rscale)**alpha) / (1 + (r_cut / rscale)**alpha)
        rho_star = rho_at_cut

    bound = r200
    if r_cut is not None and r_decay is not None:
        bound = r_cut + 15.0 * r_decay

    return r200, p0, ps, bound, rho_star, delta, None


def get_extra_nfw_mass(p0, ps, bound, model, rscale, r1, rc, r_cut=None, rho_star=None, delta=None, r_decay=None):
    """
    Enclosed mass M(r) at radius r=bound for NFW or cored profiles, with optional Zemp cutoff beyond r_cut.
    """
    r = bound
    rs = rscale
    if model == "cored":
        C3 = 4 * np.pi * (p0 * (rc**2) * (r1 - rc * np.arctan(r1 / rc)) - ps * (rs**3) * (np.log((rs + r1) / rs) - r1 / (rs + r1)))
        if r <= r1:
            m = 4.0 * np.pi * p0 * (rc**2) * (r - rc * np.arctan(r / rc))
        elif r_cut is not None and r > r_cut and rho_star is not None and delta is not None and r_decay is not None:
            m_at_cut = 4.0 * np.pi * ps * (rs**3) * (np.log((rs + r_cut) / rs) - r_cut / (rs + r_cut)) + C3
            m_cut_branch = (
                4.0 * np.pi * rho_star * (r_cut**(-delta)) * np.exp(r_cut / r_decay) * r_decay**(delta + 3)
                * scipy_gamma(delta + 3) * (gammaincc(delta + 3, r_cut / r_decay) - gammaincc(delta + 3, r / r_decay))
            )
            m = m_at_cut + m_cut_branch
        else:
            m = 4.0 * np.pi * ps * (rs**3) * (np.log((rs + r) / rs) - r / (rs + r)) + C3
    elif model == "nfw":
        if r_cut is not None and r > r_cut and rho_star is not None and delta is not None and r_decay is not None:
            m_at_cut = 4.0 * np.pi * p0 * (rs**3) * (np.log((rs + r_cut) / rs) - r_cut / (rs + r_cut))
            m_cut_branch = (
                4.0 * np.pi * rho_star * (r_cut**(-delta)) * np.exp(r_cut / r_decay) * r_decay**(delta + 3)
                * scipy_gamma(delta + 3) * (gammaincc(delta + 3, r_cut / r_decay) - gammaincc(delta + 3, r / r_decay))
            )
            m = m_at_cut + m_cut_branch
        else:
            m = 4.0 * np.pi * p0 * (rs**3) * (np.log((rs + r) / rs) - r / (rs + r))
    return m


def density_function(
    scale_length, mass, radius, model, r1=None, rc=None, p0=None, ps=None,
    r_cut=None, rho_star=None, delta=None, r_decay=None, n=None, d=None,
):
    """
    Density ρ(r) for the chosen model. If r_cut, rho_star, delta, r_decay are provided, uses Zemp cutoff for r > r_cut.
    """
    if model == "plummer":
        density = (
            (3 * mass)
            / (4 * np.pi * scale_length**3)
            * (1 + radius**2 / scale_length**2) ** (-5 / 2)
        )
    elif model == "cored":
        rs = scale_length
        radius_array = np.atleast_1d(radius)
        density = []
        for r in radius_array:
            if r <= r1:
                density.append(p0 / (1 + (r / rc) ** 2))
            elif r_cut is not None and r > r_cut and rho_star is not None and delta is not None and r_decay is not None:
                density.append(rho_star * (r / r_cut)**delta * np.exp(-(r - r_cut) / r_decay))
            else:
                density.append(ps / ((r / rs) * (1 + (r / rs)) ** 2))
        density = np.array(density)
        if np.isscalar(radius):
            density = density[0]
    elif model == "nfw":
        radius_safe = np.where(radius == 0, 1e-10, radius)
        rs = scale_length
        density_nfw = p0 / ((radius_safe / rs) * (1 + (radius_safe / rs)) ** 2)
        if r_cut is not None and rho_star is not None and delta is not None and r_decay is not None and r_decay > 0:
            density_cut = rho_star * (radius_safe / r_cut)**delta * np.exp(-(radius_safe - r_cut) / r_decay)
            density = np.where(radius_safe <= r_cut, density_nfw, density_cut)
        else:
            density = density_nfw
    elif model == "hernquist":
        density = (
            1
            / (2 * np.pi)
            * mass
            * scale_length
            / (radius * (radius + scale_length) ** 3)
        )
    elif model == "einasto":
        rs = scale_length
        h = rs / d**n
        coeff = mass / (4.0 * np.pi * h**3 * n * scipy_gamma(3.0 * n))
        radius_safe = np.where(radius == 0, 1e-10, radius)
        s_term = (d**n * radius_safe / rs) ** (1.0 / n)
        density = coeff * np.exp(-s_term)

    return density


def mass_enclosed_function(
    scale_length,
    mass,
    radius,
    model,
    r1=None,
    rc=None,
    p0=None,
    ps=None,
    r_cut=None,
    rho_star=None,
    delta=None,
    r_decay=None,
    n=None,
    d=None,
):
    return (
        4
        * np.pi
        * radius**2
        * density_function(
            scale_length, mass, radius, model, r1, rc, p0, ps,
            r_cut, rho_star, delta, r_decay, n, d,
        )
    )


def counts_per_histogram_bin(
    scale_length,
    mass,
    radius,
    mass_per_particle,
    bin_width,
    model,
    r1=None,
    rc=None,
    p0=None,
    ps=None,
    r_cut=None,
    rho_star=None,
    delta=None,
    r_decay=None,
    n=None,
    d=None,
):
    return (
        mass_enclosed_function(
            scale_length, mass, radius, model, r1, rc, p0, ps,
            r_cut, rho_star, delta, r_decay, n, d,
        )
        * (1 / mass_per_particle)
        * bin_width
    )


def single_scatter_plot(
    x,
    y,
    z,
    time,
    my_path,
    save_dir,
    type,
    index,
    parameter_name,
    run_type,
    softening_parameter,
    model_l,
    model_d,
    rscale_l,
    rscale_d,
    axis_lim=None,
):
    if type == "baryonic":
        color = "blue"
        model = model_l
        rscale = rscale_l
    elif type == "dark":
        color = "red"
        model = model_d
        rscale = rscale_d
    else:
        color = "purple"
        if model_l == "plummer" and model_d == "plummer":
            model = model_l
        else:
            model = model_l if model_l != "plummer" else model_d
        rscale = max(rscale_l, rscale_d)

    if axis_lim is None:
        if model == "plummer":
            axis_lim = 10 * rscale
        else:
            axis_lim = 100 * rscale

    fig = plt.figure(figsize=(10, 8))
    fig.suptitle(
        f"{type.capitalize()} Matter: {parameter_name}'s Parameters with {run_type.replace('_', ' ').title()} and {softening_parameter.replace('_', ' ').title()}"
    )
    fig.add_subplot(2, 2, 1)
    plt.scatter(x, y, marker=".", s=0.1, alpha=0.5, c=color)
    plt.title("X vs Y")
    plt.axis([-axis_lim, axis_lim, -axis_lim, axis_lim])
    plt.xlabel("x (kpc)")
    plt.ylabel("y (kpc)")
    fig.add_subplot(2, 2, 2)
    plt.scatter(y, z, marker=".", s=0.1, alpha=0.5, c=color)
    plt.title("Y vs Z")
    plt.axis([-axis_lim, axis_lim, -axis_lim, axis_lim])
    plt.xlabel("y (kpc)")
    plt.ylabel("z (kpc)")
    fig.add_subplot(2, 2, 3)
    plt.scatter(x, z, marker=".", s=0.1, alpha=0.5, c=color)
    plt.title("X vs Z")
    plt.axis([-axis_lim, axis_lim, -axis_lim, axis_lim])
    plt.xlabel("x (kpc)")
    plt.ylabel("z (kpc)")
    fig.add_subplot(2, 2, 4)
    plt.text(0.5, 0.5, f"Time: {time} Gyr", fontsize=12, ha="center")
    plt.axis("off")
    plt.subplots_adjust(hspace=0.5)
    fig_save_name = f"{parameter_name}_{run_type}_{softening_parameter}_{type}_matter_cartisean_position"
    fig.savefig(f"{save_dir}/scatter/{fig_save_name}_{str(index)}_s.png")
    plt.close()


def seperated_scatter_plot(
    light_x,
    light_y,
    light_z,
    dark_x,
    dark_y,
    dark_z,
    time,
    my_path,
    save_dir,
    index,
    parameter_name,
    run_type,
    softening_parameter,
    model_l,
    model_d,
    rscale_l,
    rscale_d,
    axis_lim=None,
):
    if axis_lim is None:
        if model_l == "plummer" and model_d == "plummer":
            axis_lim = 10 * max(rscale_l, rscale_d)
        else:
            axis_lim = 100 * max(rscale_l, rscale_d)

    fig = plt.figure(figsize=(10, 8))
    fig.suptitle(
        f"Seperated Matter: {parameter_name}'s Parameters with {run_type.replace('_', ' ').title()} and {softening_parameter.replace('_', ' ').title()}"
    )
    fig.add_subplot(2, 2, 1)
    plt.scatter(dark_x, dark_y, marker=".", s=0.1, alpha=0.5, c="red")
    plt.scatter(light_x, light_y, marker=".", s=0.1, alpha=0.5, c="blue")
    plt.title("X vs Y")
    plt.axis([-axis_lim, axis_lim, -axis_lim, axis_lim])
    plt.xlabel("x (kpc)")
    plt.ylabel("y (kpc)")
    fig.add_subplot(2, 2, 2)
    plt.scatter(dark_y, dark_z, marker=".", s=0.5, alpha=0.1, c="red")
    plt.scatter(light_y, light_z, marker=".", s=0.5, alpha=0.1, c="blue")
    plt.title("Y vs Z")
    plt.axis([-axis_lim, axis_lim, -axis_lim, axis_lim])
    plt.xlabel("y (kpc)")
    plt.ylabel("z (kpc)")
    fig.add_subplot(2, 2, 3)
    plt.scatter(dark_x, dark_z, marker=".", s=0.5, alpha=0.1, c="red")
    plt.scatter(light_x, light_z, marker=".", s=0.5, alpha=0.1, c="blue")
    plt.title("X vs Z")
    plt.axis([-axis_lim, axis_lim, -axis_lim, axis_lim])
    plt.xlabel("x (kpc)")
    plt.ylabel("z (kpc)")
    fig.add_subplot(2, 2, 4)
    plt.text(0.5, 0.5, f"Time: {time} Gyr", fontsize=12, ha="center")
    plt.axis("off")
    plt.subplots_adjust(hspace=0.5)
    fig_save_name = f"{parameter_name}_{run_type}_{softening_parameter}_seperated_matter_cartisean_position"
    fig.savefig(f"{save_dir}/scatter/{fig_save_name}_{str(index)}_s.png")
    plt.close()


def density_profile_hist(
    rscale_l,
    rscale_d,
    mass_l,
    mass_d,
    light_r,
    dark_r,
    model_l,
    model_d,
    combined_r,
    radius_array_hist,
    radius_array_theoretical,
    mass_per_particle_l,
    mass_per_particle_d,
    nbodies_l,
    nbodies_d,
    time,
    my_path,
    save_dir,
    parameter_name,
    run_type,
    softening_parameter,
    index,
    bin_width,
    r1_l=None,
    rc_l=None,
    p0_l=None,
    ps_l=None,
    r1_d=None,
    rc_d=None,
    p0_d=None,
    ps_d=None,
    r_cut_l=None,
    rho_star_l=None,
    delta_l=None,
    r_decay_l=None,
    r_cut_d=None,
    rho_star_d=None,
    delta_d=None,
    r_decay_d=None,
    n_l=None,
    n_d=None,
    d_l=None,
    d_d=None,
    view_xlim=None,
):
    # Calculating theoretical density profiles
    if nbodies_l != 0:
        theoretical_baryon_density = counts_per_histogram_bin(
            rscale_l,
            mass_l,
            radius_array_theoretical,
            mass_per_particle_l,
            bin_width,
            model_l,
            r1_l,
            rc_l,
            p0_l,
            ps_l,
            r_cut_l,
            rho_star_l,
            delta_l,
            r_decay_l,
            n_l,
            d_l,
        )
    else:
        theoretical_baryon_density = np.zeros(len(radius_array_theoretical))
    if nbodies_d != 0:
        theoretical_dark_density = counts_per_histogram_bin(
            rscale_d,
            mass_d,
            radius_array_theoretical,
            mass_per_particle_d,
            bin_width,
            model_d,
            r1_d,
            rc_d,
            p0_d,
            ps_d,
            r_cut_d,
            rho_star_d,
            delta_d,
            r_decay_d,
            n_d,
            d_d,
        )
    else:
        theoretical_dark_density = np.zeros(len(radius_array_theoretical))
    theoretical_combined_density = theoretical_dark_density + theoretical_baryon_density

    # Calculating axis limits
    if model_l == "plummer" or model_l == "hernquist":
        baryon_xlim = 10 * rscale_l
    else:
        baryon_xlim = 100 * rscale_l

    if model_d == "plummer" or model_d == "hernquist":
        dark_xlim = 10 * rscale_d
    else:
        dark_xlim = 10 * rscale_d
    combined_xlim = max(baryon_xlim, dark_xlim)
    if view_xlim is not None:
        baryon_xlim = dark_xlim = combined_xlim = view_xlim

    def _ylim(profile):
        peak = float(np.max(profile)) if len(profile) else 0.0
        return 1.1 * peak if peak > 0 else 1.0

    baryon_ylim = _ylim(theoretical_baryon_density)
    dark_ylim = _ylim(theoretical_dark_density)
    combined_ylim = _ylim(theoretical_combined_density)

    fig = plt.figure(figsize=(10, 8))
    fig.suptitle(
        f"Density Profile: {parameter_name}'s Parameters with {run_type.replace('_', ' ').title()} and {softening_parameter.replace('_', ' ').title()}"
    )
    fig.add_subplot(2, 2, 1)
    plt.plot([], [], " ", label=f"{nbodies_l} Particles")
    plt.plot(
        radius_array_theoretical,
        theoretical_baryon_density,
        label="Theoretical (Baryonic)",
        color="teal",
    )
    plt.hist(
        light_r,
        bins=np.arange(
            min(radius_array_hist), max(radius_array_hist) + bin_width / 2, bin_width
        ),
        label="Simulation (Baryonic)",
        color="blue",
    )
    plt.legend()
    plt.xlim(0, baryon_xlim)
    plt.ylim(0, baryon_ylim)
    plt.ylabel("N")
    plt.title("Baryonic Matter Density Profile")
    fig.add_subplot(2, 2, 2)
    plt.plot([], [], " ", label=f"{nbodies_d} Particles")
    plt.plot(
        radius_array_theoretical,
        theoretical_dark_density,
        label="Theoretical (Dark)",
        color="pink",
    )
    plt.hist(
        dark_r,
        bins=np.arange(
            min(radius_array_hist), max(radius_array_hist) + bin_width / 2, bin_width
        ),
        label="Simulation (Dark)",
        color="red",
    )
    plt.xlim(0, dark_xlim)
    plt.ylim(0, dark_ylim)
    plt.legend()
    plt.title("Dark Matter Density Profile")
    fig.add_subplot(2, 2, 3)
    plt.plot([], [], " ", label=f"{nbodies_l + nbodies_d} Particles")
    plt.plot(
        radius_array_theoretical,
        theoretical_combined_density,
        label="Theoretical (Combined)",
        color="#D8BFD8",
    )
    plt.hist(
        combined_r,
        bins=np.arange(
            min(radius_array_hist), max(radius_array_hist) + bin_width / 2, bin_width
        ),
        label="Simulation (Combined)",
        color="purple",
    )
    plt.xlim(0, combined_xlim)
    plt.ylim(0, combined_ylim)
    plt.ylabel("N")
    plt.legend()
    plt.xlabel("r (kpc)")
    plt.title("Combined Density Profile")
    fig.add_subplot(2, 2, 4)
    plt.plot(
        radius_array_theoretical,
        theoretical_combined_density,
        label="Theoretical (Combined)",
        color="#D8BFD8",
    )
    plt.plot(
        radius_array_theoretical,
        theoretical_baryon_density,
        label="Theoretical (Baryonic)",
        color="teal",
    )
    plt.plot(
        radius_array_theoretical,
        theoretical_dark_density,
        label="Theoretical (Dark)",
        color="pink",
    )
    if max(theoretical_baryon_density) > max(theoretical_dark_density):
        plt.hist(
            combined_r,
            bins=np.arange(
                min(radius_array_hist),
                max(radius_array_hist) + bin_width / 2,
                bin_width,
            ),
            label="Simulation (Combined)",
            color="purple",
        )
        plt.hist(
            light_r,
            bins=np.arange(
                min(radius_array_hist),
                max(radius_array_hist) + bin_width / 2,
                bin_width,
            ),
            label="Simulation (Baryonic)",
            color="blue",
        )
        plt.hist(
            dark_r,
            bins=np.arange(
                min(radius_array_hist),
                max(radius_array_hist) + bin_width / 2,
                bin_width,
            ),
            label="Simulation (Dark)",
            color="red",
        )
    else:
        plt.hist(
            combined_r,
            bins=np.arange(
                min(radius_array_hist),
                max(radius_array_hist) + bin_width / 2,
                bin_width,
            ),
            label="Simulation (Combined)",
            color="purple",
        )
        plt.hist(
            dark_r,
            bins=np.arange(
                min(radius_array_hist),
                max(radius_array_hist) + bin_width / 2,
                bin_width,
            ),
            label="Simulation (Dark)",
            color="red",
        )
        plt.hist(
            light_r,
            bins=np.arange(
                min(radius_array_hist),
                max(radius_array_hist) + bin_width / 2,
                bin_width,
            ),
            label="Simulation (Baryonic)",
            color="blue",
        )
    plt.legend()
    plt.xlim(0, max([baryon_xlim, dark_xlim, combined_xlim]))
    plt.ylim(0, max([baryon_ylim, dark_ylim, combined_ylim]))
    plt.xlabel("r (kpc)")
    plt.title("Overlayed Density Profiles")
    plt.subplots_adjust(hspace=0.5)
    fig.text(0.5, 0.5, f"Time: {time} Gyr", fontsize=12, ha="center", va="center")
    fig_save_name = f"{parameter_name}_{run_type}_{softening_parameter}_density_profile"
    fig.savefig(f"{save_dir}/hist/{fig_save_name}_{str(index)}_h.png")
    plt.close()


def make_movie(
    save_dir,
    parameter_name,
    frame_indices,
    graph_type,
    matter_type,
    run_type,
    softening_parameter,
):
    if graph_type == "scatter":
        filenames = [
            f"{save_dir}/scatter/{parameter_name}_{run_type}_{softening_parameter}_{matter_type}_matter_cartisean_position_{str(index)}_s.png"
            for index in frame_indices
        ]
        gif_path = f"{save_dir}/gif/{parameter_name}_{run_type}_{softening_parameter}_{matter_type}_matter_animated_scatter_plot.gif"
    else:
        filenames = [
            f"{save_dir}/hist/{parameter_name}_{run_type}_{softening_parameter}_density_profile_{str(index)}_h.png"
            for index in frame_indices
        ]
        gif_path = f"{save_dir}/gif/{parameter_name}_{run_type}_{softening_parameter}_animated_density_plot.gif"

    with imageio.get_writer(gif_path, mode="I", duration=0.2) as writer:
        for filename in filenames:
            writer.append_data(imageio.imread(filename))


def read_nbody_snapshot(path):
    """Read a milkyway_nbody body file, including the hasLMC header line."""
    header_rows = 0
    columns = None
    with open(path) as handle:
        for line in handle:
            header_rows += 1
            stripped = line.lstrip()
            if stripped.startswith("#"):
                columns = stripped.lstrip("#").split()
                break
    if not columns:
        raise ValueError(f"No column header in {path}")

    data = np.loadtxt(path, delimiter=",", skiprows=header_rows)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    column_index = {name: i for i, name in enumerate(columns)}
    return (
        data[:, column_index["ignore"]],
        data[:, column_index["x"]],
        data[:, column_index["y"]],
        data[:, column_index["z"]],
    )


def count_bodies(path):
    count = 0
    past_header = False
    with open(path) as handle:
        for line in handle:
            if not past_header:
                if line.lstrip().startswith("#"):
                    past_header = True
                continue
            stripped = line.strip()
            if stripped and not stripped.startswith("<"):
                count += 1
    return count


def collect_frames(bin_dir, final_path):
    """Initial snapshot, numbered build/bin outputs, then the final -o file if it matches."""
    frames = []
    initial_path = os.path.join(bin_dir, "initial.out")
    reference_count = None
    if os.path.isfile(initial_path):
        reference_count = count_bodies(initial_path)
        frames.append(-1)

    steps = sorted(int(name) for name in os.listdir(bin_dir) if name.isdigit())
    if reference_count is None and steps:
        reference_count = count_bodies(os.path.join(bin_dir, str(steps[0])))
    frames.extend(steps)

    final_index = None
    if os.path.isfile(final_path):
        final_count = count_bodies(final_path)
        if reference_count is not None and final_count == reference_count:
            final_index = (steps[-1] + 1) if steps else 0
            frames.append(final_index)
        else:
            print(
                f"Skipping {final_path}: {final_count} bodies, "
                f"snapshots have {reference_count}. It is not the final state of this run."
            )
    return frames, final_index, initial_path


def frame_path(index, bin_dir, final_path, final_index):
    if index == -1:
        return os.path.join(bin_dir, "initial.out")
    if final_index is not None and index == final_index:
        return final_path
    return os.path.join(bin_dir, str(index))


def enclosed_mass(model, mass, rscale, radius, p0, ps, r1, rc, r_cut, rho_star, delta, r_decay):
    """Enclosed mass within radius. Plummer uses the analytic profile; NFW/cored use the shared helper."""
    if model == "plummer":
        return mass * radius**3 * (radius**2 + rscale**2) ** (-1.5)
    if model in ("nfw", "cored"):
        return get_extra_nfw_mass(
            p0, ps, radius, model, rscale, r1, rc,
            r_cut=r_cut, rho_star=rho_star, delta=delta, r_decay=r_decay,
        )
    return mass


def main():
    root = os.path.abspath(os.path.dirname(__file__))
    bin_dir = os.path.join(root, "build", "bin")
    final_path = os.path.join(root, "output", "output.out")
    save_dir = os.path.join(root, "output", "plots")

    # run_nbody.sh -i arguments: evolve time, time ratio, rscale_l, light radius ratio,
    # baryon mass, light mass ratio
    evolve_time = 10.0
    time_ratio = 1.0
    radius_1 = 0.2
    radius_2 = 0.054054
    mass_1 = 4.5
    mass_2 = 0.000136345

    # for_developers.lua model settings.
    # comp2 is NFW with rcut = 10; nbody sets rdecay = 0.3 * rcut (Zemp tail).
    nbodies_l = 0
    nbodies_d = 50000
    model_l = "plummer"
    model_d = "nfw"
    r_cut_l = 0.0
    r_decay_l = 0.3 * r_cut_l if r_cut_l > 0 else 0.0
    r_cut_d = 10.0
    r_decay_d = 0.3 * r_cut_d if r_cut_d > 0 else 0.0
    r1_l = 0.0
    rc_l = 0.0
    r1_d = 0.0
    rc_d = 0.0
    n_l = 1.0
    n_d = 1.0

    parameter_name = "for_developers"
    run_type = "null_potential"
    extra_parameter = "sidm_nfw"

    rscale_l = radius_1
    rscale_d = (radius_1 * (1.0 - radius_2)) / radius_2
    mass_l = mass_1
    mass_d_param = (mass_1 * (1.0 - mass_2)) / mass_2
    mass_d = mass_d_param

    r_cut_l_eff = r_cut_l if r_cut_l and r_decay_l > 0 else None
    r_cut_d_eff = r_cut_d if r_cut_d and r_decay_d > 0 else None

    if model_l in ("plummer", "hernquist"):
        p0_l = ps_l = rho_star_l = delta_l = d_l = None
        bound_l = None
    else:
        _, p0_l, ps_l, bound_l, rho_star_l, delta_l, d_l = set_vars(
            mass_l, rscale_l, model_l, r1_l, rc_l, r_cut_l_eff, r_decay_l, n=n_l
        )
    if model_d in ("plummer", "hernquist"):
        p0_d = ps_d = rho_star_d = delta_d = d_d = None
        bound_d = None
    else:
        _, p0_d, ps_d, bound_d, rho_star_d, delta_d, d_d = set_vars(
            mass_d_param, rscale_d, model_d, r1_d, rc_d, r_cut_d_eff, r_decay_d, n=n_d
        )

    # Same crossing-time step used by calculateTimestepMixedDwarf, with NFW enclosed mass.
    mass_enc_d = enclosed_mass(
        model_d, mass_d_param, rscale_d, rscale_l, p0_d, ps_d, r1_d, rc_d,
        r_cut_d_eff, rho_star_d, delta_d, r_decay_d,
    )
    mass_enc_l = enclosed_mass(
        model_l, mass_l, rscale_l, rscale_d, p0_l, ps_l, r1_l, rc_l,
        r_cut_l_eff, rho_star_l, delta_l, r_decay_l,
    )

    s1 = (rscale_l) ** 3 / (mass_enc_d + mass_l)
    s2 = (rscale_d) ** 3 / (mass_enc_l + mass_d_param)

    if s1 < s2:
        s = s1
    else:
        s = s2

    timestep = (1.0 / 100.0) * ((np.pi * (4.0 / 3.0) * s) ** (1.0 / 2.0))

    # Particle mass is the enclosed mass of the cutoff profile out to r_cut + 15 r_decay.
    if bound_l is not None and model_l != "einasto":
        mass_l = enclosed_mass(
            model_l, mass_l, rscale_l, bound_l, p0_l, ps_l, r1_l, rc_l,
            r_cut_l_eff, rho_star_l, delta_l, r_decay_l,
        )
    if bound_d is not None and model_d != "einasto":
        mass_d = enclosed_mass(
            model_d, mass_d_param, rscale_d, bound_d, p0_d, ps_d, r1_d, rc_d,
            r_cut_d_eff, rho_star_d, delta_d, r_decay_d,
        )

    # Axes follow the cutoff tail (past r_cut), not the cutoff radius itself.
    profile_bounds = [bound for bound in (bound_l, bound_d) if bound]
    view_xlim = max(profile_bounds) if profile_bounds else None

    create_directories(save_dir)

    # Width follows the scale length of the component that has particles.
    # min(rscale)/5 uses the empty baryon scale (0.2 kpc) and makes 0.04 kpc bins.
    populated_scales = []
    if nbodies_l != 0:
        populated_scales.append(rscale_l)
    if nbodies_d != 0:
        populated_scales.append(rscale_d)
    if not populated_scales:
        populated_scales = [rscale_l, rscale_d]
    bin_width = min(populated_scales) / 2
    if view_xlim is not None:
        radius_max = view_xlim
    elif model_l == "plummer" and model_d == "plummer":
        radius_max = 10 * max(rscale_l, rscale_d)
    else:
        radius_max = 10 * max(rscale_l, rscale_d)
    radius_array_theoretical = np.arange(1e-6, radius_max, 0.001)
    radius_array_hist = np.concatenate(
        (np.array([0.0]), np.arange(bin_width / 2, radius_max, bin_width))
    )

    if nbodies_l != 0:
        mass_per_particle_l = mass_l / nbodies_l
    else:
        mass_per_particle_l = 0
    if nbodies_d != 0:
        mass_per_particle_d = mass_d / nbodies_d
    else:
        mass_per_particle_d = 0

    frames, final_index, _initial_path = collect_frames(bin_dir, final_path)
    if not frames:
        raise FileNotFoundError(f"No nbody snapshots found in {bin_dir}")

    print(
        f"evolve {evolve_time} Gyr (time ratio {time_ratio}), "
        f"dt {timestep:.6e} Gyr, rscale_d {rscale_d:.4f} kpc, "
        f"dark mass within bound {mass_d:.4f}, "
        f"mass per dark particle {mass_per_particle_d:.6e}"
    )
    print(f"Plotting {len(frames)} frames into {save_dir}")

    my_path = root
    for frame_number, i in enumerate(frames, start=1):
        snapshot_path = frame_path(i, bin_dir, final_path, final_index)
        print(f"[{frame_number}/{len(frames)}] {os.path.basename(snapshot_path)}")
        typ, x, y, z = read_nbody_snapshot(snapshot_path)
        if i == -1:
            time = 0.0
        elif final_index is not None and i == final_index:
            time = evolve_time
        else:
            time = i * timestep
        
        # Create boolean masks for light (type 0) and dark (type 1) matter
        light_mask = typ == 0
        dark_mask = typ == 1
        
        # Extract light and dark matter data using boolean indexing
        light_x = x[light_mask]
        light_y = y[light_mask]
        light_z = z[light_mask]
        dark_x = x[dark_mask]
        dark_y = y[dark_mask]
        dark_z = z[dark_mask]
        
        # Combined data (all particles)
        combined_x = x
        combined_y = y
        combined_z = z

        # Making scatter and histogram plots
        if nbodies_l != 0:
            single_scatter_plot(
                light_x,
                light_y,
                light_z,
                time,
                my_path,
                save_dir,
                "baryonic",
                i,
                parameter_name,
                run_type,
                extra_parameter,
                model_l,
                model_d,
                rscale_l,
                rscale_d,
                axis_lim=view_xlim,
            )
        if nbodies_d != 0:
            single_scatter_plot(
                dark_x,
                dark_y,
                dark_z,
                time,
                my_path,
                save_dir,
                "dark",
                i,
                parameter_name,
                run_type,
                extra_parameter,
                model_l,
                model_d,
                rscale_l,
                rscale_d,
                axis_lim=view_xlim,
            )
        if nbodies_l != 0 and nbodies_d != 0:
            single_scatter_plot(
                combined_x,
                combined_y,
                combined_z,
                time,
                my_path,
                save_dir,
                "combined",
                i,
                parameter_name,
                run_type,
                extra_parameter,
                model_l,
                model_d,
                rscale_l,
                rscale_d,
                axis_lim=view_xlim,
            )
            seperated_scatter_plot(
                light_x,
                light_y,
                light_z,
                dark_x,
                dark_y,
                dark_z,
                time,
                my_path,
                save_dir,
                i,
                parameter_name,
                run_type,
                extra_parameter,
                model_l,
                model_d,
                rscale_l,
                rscale_d,
                axis_lim=view_xlim,
            )

        # Calculate radial distances (arrays are already numpy arrays)
        light_r = np.sqrt(light_x**2 + light_y**2 + light_z**2)
        dark_r = np.sqrt(dark_x**2 + dark_y**2 + dark_z**2)
        combined_r = np.concatenate((light_r, dark_r))

        density_profile_hist(
            rscale_l,
            rscale_d,
            mass_l,
            mass_d,
            light_r,
            dark_r,
            model_l,
            model_d,
            combined_r,
            radius_array_hist,
            radius_array_theoretical,
            mass_per_particle_l,
            mass_per_particle_d,
            nbodies_l,
            nbodies_d,
            time,
            my_path,
            save_dir,
            parameter_name,
            run_type,
            extra_parameter,
            i,
            bin_width,
            r1_l,
            rc_l,
            p0_l,
            ps_l,
            r1_d,
            rc_d,
            p0_d,
            ps_d,
            r_cut_l_eff,
            rho_star_l,
            delta_l,
            r_decay_l,
            r_cut_d_eff,
            rho_star_d,
            delta_d,
            r_decay_d,
            n_l,
            n_d,
            d_l,
            d_d,
            view_xlim=view_xlim,
        )

    if nbodies_l == 0:
        matter_type_list = ["dark"]
    elif nbodies_d == 0:
        matter_type_list = ["baryonic"]
    else:
        matter_type_list = ["baryonic", "dark", "combined", "seperated"]

    for matter_type in matter_type_list:
        make_movie(
            save_dir,
            parameter_name,
            frames,
            "scatter",
            matter_type,
            run_type,
            extra_parameter,
        )

    make_movie(
        save_dir,
        parameter_name,
        frames,
        "hist",
        "None",
        run_type,
        extra_parameter,
    )


if __name__ == "__main__":
    main()
