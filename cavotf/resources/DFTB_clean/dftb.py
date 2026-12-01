# =============================================================================
#  Project:     cavOTF.py
#  File:        dftb.py
#  Author:      Sachith Wickramasinghe <sachithpw@tamu.edu>
#  Last update: 11/28/2025
#
#  Description:
#  DFTB+ input generator and dmu calculator.
# =============================================================================

import os
import inspect
import numpy as np
#from ase.build import molecule
from ase.calculators.dftb import Dftb
from ase import Atoms


# Default calculator options (can be overridden via cavotf [dftb] config section)
# DEFAULT_CALCULATOR_OPTIONS = {
#     "label": "O33H66",
#     "Hamiltonian_SCC": "Yes",
#     "Hamiltonian_SCCTolerance": 1e-5,
#     "Hamiltonian_MaxSCCIterations": 400,
#     "Hamiltonian_Mixer": "Anderson { MixingParameter = 0.026 }",
#     "Hamiltonian_ConvergentSccOnly": "No",
#     "Hamiltonian_MaxAngularMomentum_": "",
#     "Hamiltonian_MaxAngularMomentum_O": "p",
#     "Hamiltonian_MaxAngularMomentum_H": "s",
#     "Hamiltonian_Charge": 0.0,
#     "Hamiltonian_ReadInitialCharges": "Yes",
#     "Hamiltonian_SpinConstants": "{O = { -0.035 -0.030 -0.030 -0.028 } H = { -0.072 }}",
#     "Options_WriteDetailedXml": "No",
#     "Options_WriteEigenvectors": "No",
#     "Options_WriteResultsTag": "Yes",
#     "kpts": (3, 3, 3),
# }


DEFAULT_CALCULATOR_OPTIONS = {
    "label": "O33H66",
    "Hamiltonian_SCC": "Yes",
    "Hamiltonian_SCCTolerance": 1e-5,
    "Hamiltonian_MaxSCCIterations": 400,
    "Hamiltonian_Mixer": "Anderson { MixingParameter = 0.026 }",
    "Hamiltonian_ConvergentSccOnly": "No",
    "Hamiltonian_Charge": 0.0,
    "Hamiltonian_ReadInitialCharges": "Yes",
    "Options_WriteDetailedXml": "No",
    "Options_WriteEigenvectors": "No",
    "Options_WriteResultsTag": "Yes",
    "kpts": (3, 3, 3),
}

_CALCULATOR_OPTIONS = dict(DEFAULT_CALCULATOR_OPTIONS)
_CALCULATOR_BACKEND = "dftb"
_ORBMOL_OPTIONS = {
    "device": "cpu",
    "precision": "float32-high",
    "charge": 0.0,
    "spin": 1,
    "pbc": True,
    "compile": False,
    "expose_experimental_charges": True,
}
_AIMNET2_OPTIONS = {
    "model": "aimnet2",
    "device": "cpu",
    "charge": 0.0,
    "spin": 1,
    "pbc": True,
    "compile": False,
    "lrcoulomb_method": "ewald",
    "ewald_accuracy": 1e-6,
    "cutoff": None,
    "dsf_alpha": None,
    "ensemble_member": 0,
}
_ORBMOL_CALCULATOR = None
_ORBMOL_CALCULATOR_KEY = None
_ORBMOL_CHARGE_KEYS = ("charges", "latent_charges", "atomic_charges", "partial_charges")
_AIMNET2_CALCULATOR = None
_AIMNET2_CALCULATOR_KEY = None


def set_calculator_options(overrides: dict[str, object]):
    """Update calculator options from configuration overrides."""

    global _CALCULATOR_OPTIONS
    merged = dict(DEFAULT_CALCULATOR_OPTIONS)
    for key, value in overrides.items():
        if isinstance(value, str):
            value = " ".join(value.replace("\\n", " ").replace("\\\n", " ").split())
        if value is None:
            merged.pop(key, None)
        else:
            merged[key] = value
    _CALCULATOR_OPTIONS = merged


def set_calculator_backend(engine: str):
    """Select the calculator backend used by this template."""

    global _CALCULATOR_BACKEND
    normalized = engine.strip().lower().replace("_", "-")
    if normalized == "dftb+":
        normalized = "dftb"
    elif normalized in {"orbmol", "orbmol2"}:
        normalized = "orbmol-v2"
    elif normalized in {"aimnet", "aimnet-2"}:
        normalized = "aimnet2"
    if normalized not in {"dftb", "orbmol-v2", "aimnet2"}:
        raise ValueError(f"Unsupported calculator backend: {engine}")
    _CALCULATOR_BACKEND = normalized


def set_orbmol_options(overrides: dict[str, object]):
    """Update OrbMol-v2 runtime options from configuration."""

    global _ORBMOL_OPTIONS, _ORBMOL_CALCULATOR, _ORBMOL_CALCULATOR_KEY
    merged = dict(_ORBMOL_OPTIONS)
    for key, value in overrides.items():
        if key in merged:
            merged[key] = value
    if merged != _ORBMOL_OPTIONS:
        _ORBMOL_CALCULATOR = None
        _ORBMOL_CALCULATOR_KEY = None
    _ORBMOL_OPTIONS = merged


def set_aimnet2_options(overrides: dict[str, object]):
    """Update AIMNet2 runtime options from configuration."""

    global _AIMNET2_OPTIONS, _AIMNET2_CALCULATOR, _AIMNET2_CALCULATOR_KEY
    merged = dict(_AIMNET2_OPTIONS)
    for key, value in overrides.items():
        if key in merged:
            merged[key] = value
    if merged != _AIMNET2_OPTIONS:
        _AIMNET2_CALCULATOR = None
        _AIMNET2_CALCULATOR_KEY = None
    _AIMNET2_OPTIONS = merged


def configure_calculator(
    engine: str = "dftb",
    dftb_options=None,
    orbmol_options=None,
    aimnet2_options=None,
):
    """Configure the active calculator backend and its options."""

    set_calculator_backend(engine)
    numerical_threads = os.environ.get("CAVOTF_LOCAL_THREADS")
    if numerical_threads is not None and _CALCULATOR_BACKEND in {"aimnet2", "orbmol-v2"}:
        try:
            import torch
        except ImportError as exc:
            extra = "aimnet2" if _CALCULATOR_BACKEND == "aimnet2" else "orbmol"
            raise RuntimeError(f'Install PyTorch and the backend with pip install "cavotf[{extra}]"') from exc
        torch.set_num_threads(int(numerical_threads))
        torch.set_num_interop_threads(1)
    if dftb_options is not None:
        set_calculator_options(dftb_options)
    if orbmol_options is not None:
        set_orbmol_options(orbmol_options)
    if aimnet2_options is not None:
        set_aimnet2_options(aimnet2_options)


def _orbmol_calculator():
    global _ORBMOL_CALCULATOR, _ORBMOL_CALCULATOR_KEY

    options = dict(_ORBMOL_OPTIONS)
    key = (
        options["device"],
        options["precision"],
        options["compile"],
        options["expose_experimental_charges"],
    )
    if _ORBMOL_CALCULATOR is not None and _ORBMOL_CALCULATOR_KEY == key:
        return _ORBMOL_CALCULATOR

    if options["compile"] is False:
        os.environ.setdefault("TORCHDYNAMO_DISABLE", "1")
        os.environ.setdefault("TORCH_COMPILE_DISABLE", "1")
    if "CACHED_PATH_CACHE_ROOT" not in os.environ and os.environ.get("XDG_CACHE_HOME"):
        os.environ["CACHED_PATH_CACHE_ROOT"] = os.path.join(
            os.environ["XDG_CACHE_HOME"],
            "cached_path",
        )
    if "TORCHINDUCTOR_CACHE_DIR" not in os.environ and os.environ.get("XDG_CACHE_HOME"):
        os.environ["TORCHINDUCTOR_CACHE_DIR"] = os.path.join(
            os.environ["XDG_CACHE_HOME"],
            "torchinductor",
        )

    try:
        from orb_models.forcefield import pretrained
        try:
            from orb_models.forcefield.inference.calculator import ORBCalculator
        except ImportError:
            from orb_models.forcefield.calculator import ORBCalculator
    except ImportError as exc:
        raise RuntimeError(
            "OrbMol-v2 simulations require the optional 'orb-models' package. "
            "Install it with 'pip install \"orb-models>=0.7.0\"' or "
            "'pip install \"cavotf[orbmol]\"'."
        ) from exc

    pretrained_kwargs = {
        "device": options["device"],
        "precision": options["precision"],
    }
    if options["compile"] is not None:
        pretrained_kwargs["compile"] = options["compile"]
    if _supports_keyword(pretrained.orbmol_v2, "expose_experimental_charges"):
        pretrained_kwargs["expose_experimental_charges"] = options[
            "expose_experimental_charges"
        ]

    model, atoms_adapter = pretrained.orbmol_v2(**pretrained_kwargs)
    if (
        options["expose_experimental_charges"]
        and "charges" not in model.properties
        and hasattr(model, "enable_charges")
    ):
        model.enable_charges()
    _ORBMOL_CALCULATOR = ORBCalculator(
        model,
        atoms_adapter=atoms_adapter,
        device=options["device"],
    )
    _ORBMOL_CALCULATOR_KEY = key
    return _ORBMOL_CALCULATOR


def _aimnet2_calculator():
    global _AIMNET2_CALCULATOR, _AIMNET2_CALCULATOR_KEY

    options = dict(_AIMNET2_OPTIONS)
    key = (
        options["model"],
        options["device"],
        options["compile"],
        options["lrcoulomb_method"],
        options["ewald_accuracy"],
        options["cutoff"],
        options["dsf_alpha"],
        options["ensemble_member"],
    )
    if _AIMNET2_CALCULATOR is not None and _AIMNET2_CALCULATOR_KEY == key:
        return _AIMNET2_CALCULATOR

    if options["compile"] is False:
        os.environ.setdefault("TORCHDYNAMO_DISABLE", "1")
        os.environ.setdefault("TORCH_COMPILE_DISABLE", "1")
    if "HF_HOME" not in os.environ and os.environ.get("XDG_CACHE_HOME"):
        os.environ["HF_HOME"] = os.path.join(os.environ["XDG_CACHE_HOME"], "huggingface")
    if "TORCHINDUCTOR_CACHE_DIR" not in os.environ and os.environ.get("XDG_CACHE_HOME"):
        os.environ["TORCHINDUCTOR_CACHE_DIR"] = os.path.join(
            os.environ["XDG_CACHE_HOME"],
            "torchinductor",
        )

    try:
        from aimnet.calculators import AIMNet2Calculator
    except ImportError as exc:
        raise RuntimeError(
            "AIMNet2 simulations require the optional 'aimnet' package. "
            "Install it with 'pip install \"cavotf[aimnet2]\"' or "
            "'pip install \"aimnet[ase]\"'."
        ) from exc

    calc = AIMNet2Calculator(
        options["model"],
        device=options["device"],
        compile_model=bool(options["compile"]),
        ensemble_member=int(options["ensemble_member"]),
    )
    method = str(options["lrcoulomb_method"]).strip().lower().replace("_", "-")
    if method and method != "none" and hasattr(calc, "set_lrcoulomb_method"):
        kwargs = {"ewald_accuracy": float(options["ewald_accuracy"])}
        if options["cutoff"] is not None:
            kwargs["cutoff"] = float(options["cutoff"])
        if options["dsf_alpha"] is not None:
            kwargs["dsf_alpha"] = float(options["dsf_alpha"])
        calc.set_lrcoulomb_method(method, **kwargs)

    _AIMNET2_CALCULATOR = calc
    _AIMNET2_CALCULATOR_KEY = key
    return _AIMNET2_CALCULATOR


def _supports_keyword(func, keyword):
    try:
        signature = inspect.signature(func)
    except (TypeError, ValueError):
        return False

    for parameter in signature.parameters.values():
        if parameter.kind == inspect.Parameter.VAR_KEYWORD:
            return True
    return keyword in signature.parameters


def _as_flat_numpy(value):
    if value is None:
        return None
    if hasattr(value, "detach"):
        value = value.detach().reshape(-1).cpu().numpy()
    return np.asarray(value, dtype=float).reshape(-1)


def _as_numpy(value):
    if value is None:
        return None
    if hasattr(value, "detach"):
        value = value.detach().cpu().numpy()
    return np.asarray(value, dtype=float)


def _extract_charge_array(results, natoms):
    if not isinstance(results, dict):
        return None

    for key in _ORBMOL_CHARGE_KEYS:
        if key not in results:
            continue
        charges = _as_flat_numpy(results[key])
        if charges is not None and charges.size == natoms:
            return charges

    for value in results.values():
        charges = _extract_charge_array(value, natoms)
        if charges is not None:
            return charges

    return None


def _aimnet2_input(atoms, require_grad=False):
    try:
        import torch
    except ImportError as exc:
        raise RuntimeError("AIMNet2 simulations require PyTorch.") from exc

    device = _AIMNET2_OPTIONS["device"]
    coord = torch.as_tensor(atoms.positions, dtype=torch.float32, device=device)
    if require_grad:
        coord.requires_grad_(True)

    data = {
        "coord": coord,
        "numbers": torch.as_tensor(atoms.numbers, dtype=torch.int64, device=device),
        "charge": torch.as_tensor(
            float(_AIMNET2_OPTIONS["charge"]),
            dtype=torch.float32,
            device=device,
        ),
        "mult": torch.as_tensor(
            float(_AIMNET2_OPTIONS["spin"]),
            dtype=torch.float32,
            device=device,
        ),
    }
    if bool(_AIMNET2_OPTIONS["pbc"]) and np.any(atoms.pbc):
        data["cell"] = torch.as_tensor(atoms.cell.array, dtype=torch.float32, device=device)
        data["pbc"] = torch.as_tensor(atoms.pbc, dtype=torch.bool, device=device)
    return data, coord


def _aimnet2_forces_charges(atoms, calc):
    data, _ = _aimnet2_input(atoms, require_grad=False)
    results = calc(data, forces=True, validate_species=True)

    forces = _as_numpy(results.get("forces"))
    charges = _as_flat_numpy(results.get("charges"))
    if forces is None:
        raise RuntimeError("AIMNet2 did not return forces.")
    if charges is None:
        raise RuntimeError("AIMNet2 did not return per-atom charges.")

    forces = np.asarray(forces, dtype=float)
    if forces.ndim == 3 and forces.shape[0] == 1:
        forces = forces[0]
    if forces.shape != (len(atoms), 3):
        raise RuntimeError(
            "AIMNet2 returned forces with unexpected shape "
            f"{forces.shape}; expected {(len(atoms), 3)}."
        )
    if charges.size != len(atoms):
        raise RuntimeError(
            "AIMNet2 returned charges with unexpected length "
            f"{charges.size}; expected {len(atoms)}."
        )

    return forces, charges


def _aimnet2_autograd_dipole_gradient(atoms, calc):
    try:
        import torch
    except ImportError as exc:
        raise RuntimeError("AIMNet2 autograd dipole gradients require PyTorch.") from exc

    with torch.enable_grad():
        data, coord = _aimnet2_input(atoms, require_grad=True)
        results = calc(data, forces=False, validate_species=True)
        charges = results.get("charges")
        if charges is None:
            raise RuntimeError("AIMNet2 did not return charges for dipole gradients.")

        charges = charges.reshape(-1)[: len(atoms)]
        positions = coord.reshape(-1, 3)[: len(atoms)]
        dipole_x = torch.sum(charges * positions[:, 0])
        gradient = torch.autograd.grad(
            dipole_x,
            coord,
            retain_graph=False,
            create_graph=False,
            allow_unused=False,
        )[0]

    return _as_flat_numpy(gradient.reshape(-1, 3)[: len(atoms), 0])


def _orbmol_predict(atoms, calc):
    batch = _orbmol_batch(atoms, calc)
    return calc.model.predict(batch)


def _orbmol_batch(atoms, calc):
    batch = calc.adapter.from_ase_atoms(
        atoms=atoms,
        max_num_neighbors=getattr(calc, "max_num_neighbors", None),
        edge_method=getattr(calc, "edge_method", None),
        half_supercell=getattr(calc, "half_supercell", None),
        device=getattr(calc, "device", _ORBMOL_OPTIONS["device"]),
    )
    if hasattr(batch, "to"):
        batch = batch.to(getattr(calc, "device", _ORBMOL_OPTIONS["device"]))
    return batch


def _orbmol_predict_latent_charges(atoms, calc):
    model = calc.model
    heads = getattr(model, "heads", {})
    if "latent_charges" not in heads or not hasattr(model, "model"):
        return None

    batch = _orbmol_batch(atoms, calc)
    base_output = model.model(batch)
    node_features = base_output["node_features"]
    charges = heads["latent_charges"](node_features, batch)
    return _as_flat_numpy(charges)


def _orbmol_autograd_dipole_gradient(atoms, calc):
    try:
        import torch
    except ImportError as exc:
        raise RuntimeError("OrbMol autograd dipole gradients require PyTorch.") from exc

    model = calc.model
    heads = getattr(model, "heads", {})
    if "latent_charges" not in heads or not hasattr(model, "model"):
        raise RuntimeError(
            "OrbMol-v2 autograd dipole gradients require a latent_charges head."
        )

    with torch.enable_grad():
        batch = _orbmol_batch(atoms, calc)
        if not hasattr(batch, "compute_differentiable_edge_vectors"):
            raise RuntimeError(
                "OrbMol-v2 autograd dipole gradients require differentiable edge vectors."
            )
        vectors, stress_displacement, generator = batch.compute_differentiable_edge_vectors(
            use_stress_displacement=False,
            use_rotation=False,
        )
        if stress_displacement is not None:
            batch.system_features["stress_displacement"] = stress_displacement
        if generator is not None:
            batch.system_features["generator"] = generator
        batch.edge_features["vectors"] = vectors

        base_output = model.model(batch)
        charges = heads["latent_charges"](base_output["node_features"], batch).reshape(-1)
        positions = batch.node_features["positions"]
        dipole_x = torch.sum(charges * positions[:, 0])
        gradient = torch.autograd.grad(
            dipole_x,
            positions,
            retain_graph=False,
            create_graph=False,
            allow_unused=False,
        )[0]
    return _as_flat_numpy(gradient[:, 0])


def _orbmol_charges(atoms, calc):
    charges = _extract_charge_array(getattr(calc, "results", {}), len(atoms))
    if charges is not None:
        return charges

    charges = _orbmol_predict_latent_charges(atoms, calc)
    if charges is not None and charges.size == len(atoms):
        return charges

    results = _orbmol_predict(atoms, calc)
    charges = _extract_charge_array(results, len(atoms))
    if charges is not None:
        return charges

    keys = ", ".join(sorted(results)) if isinstance(results, dict) else type(results).__name__
    raise RuntimeError(
        "OrbMol-v2 did not expose per-atom charges. "
        f"Available prediction keys: {keys}. "
        "cavOTF needs OrbMol-v2 latent charges for dipole coupling."
    )


def cell_lengths(box):
    """Return orthorhombic lengths in Angstrom; accept legacy cubic scalars."""
    lengths = np.asarray(box, dtype=float)
    if lengths.ndim == 0:
        lengths = np.repeat(lengths, 3)
    if lengths.shape != (3,) or not np.all(np.isfinite(lengths)) or np.any(lengths <= 0):
        raise ValueError("Cell requires a positive scalar or three finite positive lengths in Angstrom")
    return lengths


def _build_atoms(atm, coordinates, box):
    atoms = Atoms(atm, positions=coordinates)
    atoms.set_cell(cell_lengths(box))
    atoms.set_pbc(True)
    return atoms


def caldftb(atm, coordinates, box, force=True, charge=True):
    # proform single point DFTB calculation in periodic box and return forces and charges
    atoms = _build_atoms(atm, coordinates, box)

    if _CALCULATOR_BACKEND == "orbmol-v2":
        atoms.info["charge"] = _ORBMOL_OPTIONS["charge"]
        atoms.info["spin"] = _ORBMOL_OPTIONS["spin"]
        atoms.set_pbc(bool(_ORBMOL_OPTIONS["pbc"]))
        calc = _orbmol_calculator()
    elif _CALCULATOR_BACKEND == "aimnet2":
        atoms.info["charge"] = _AIMNET2_OPTIONS["charge"]
        atoms.info["spin"] = _AIMNET2_OPTIONS["spin"]
        atoms.set_pbc(bool(_AIMNET2_OPTIONS["pbc"]))
        calc = _aimnet2_calculator()
    else:
        options = dict(_CALCULATOR_OPTIONS)
        #options.setdefault("label", atm)
        options["label"] = atm
        calc = Dftb(**options)

    if _CALCULATOR_BACKEND == "aimnet2":
        forces, charges = _aimnet2_forces_charges(atoms, calc)
        return forces if force else False, charges if charge else False

    atoms.calc = calc
    if force:
        force = atoms.get_forces()
        
    if charge:
        force = atoms.get_forces()
        if _CALCULATOR_BACKEND == "orbmol-v2":
            charge = _orbmol_charges(atoms, calc)
        else:
            charge = atoms.get_charges()

    return force, charge


def getForcesCharges(rj, natoms, atm, box):
    bhr = 1.8897259886
    evdivA = 27.2114 * bhr
    rxj = rj[:natoms]
    ryj = rj[natoms: 2*natoms]
    rzj = rj[2*natoms: 3*natoms]
    coordinates = np.column_stack((rxj, ryj, rzj))

    forces, charges = caldftb(atm, coordinates/bhr, box)
    f = open('check.out', 'w')
    print(forces,file =f)
    fj = np.concatenate((forces[:,0], forces[:,1], forces[:,2]))/evdivA
    return fj, charges

def getCharges(rj, natoms, atm, box):
    bhr = 1.8897259886
    rxj = rj[:natoms]
    ryj = rj[natoms:2*natoms]
    rzj = rj[2*natoms:3*natoms]
    coordinates = np.column_stack((rxj, ryj, rzj))
    _, charges = caldftb(atm,coordinates/bhr,box, True, True)
    return charges

def getdµ(natoms, rj, μj, atm, box, dr=0.01, method=None):
        """Forward finite difference to calculate the dipole derivative
          If dr is False it will return charges instead of dipole derivative.
        """
        method = method or ("finite-difference" if dr else "charges")
        method = method.strip().lower().replace("_", "-")
        if method in {"charge", "charges", "static-charges"} or not dr:
            return getCharges(rj, natoms, atm, box)
        if method in {"autograd", "auto-grad", "analytical", "analytic"}:
            if _CALCULATOR_BACKEND not in {"orbmol-v2", "aimnet2"}:
                raise RuntimeError(
                    "dipole_derivative_method=autograd is only available with "
                    "calculator engine orbmol-v2 or aimnet2."
                )
            bhr = 1.8897259886
            rxj = rj[:natoms]
            ryj = rj[natoms:2*natoms]
            rzj = rj[2*natoms:3*natoms]
            coordinates = np.column_stack((rxj, ryj, rzj))
            atoms = _build_atoms(atm, coordinates/bhr, box)
            if _CALCULATOR_BACKEND == "orbmol-v2":
                atoms.info["charge"] = _ORBMOL_OPTIONS["charge"]
                atoms.info["spin"] = _ORBMOL_OPTIONS["spin"]
                atoms.set_pbc(bool(_ORBMOL_OPTIONS["pbc"]))
                return _orbmol_autograd_dipole_gradient(atoms, _orbmol_calculator())

            atoms.info["charge"] = _AIMNET2_OPTIONS["charge"]
            atoms.info["spin"] = _AIMNET2_OPTIONS["spin"]
            atoms.set_pbc(bool(_AIMNET2_OPTIONS["pbc"]))
            return _aimnet2_autograd_dipole_gradient(atoms, _aimnet2_calculator())
        if method not in {"fd", "finite-difference", "finite-diff", "numerical"}:
            raise ValueError(
                "Unknown dipole derivative method: "
                f"{method}. Choose charges, finite-difference, or autograd."
            )

        dµ = np.zeros(natoms) # initialize the dipole derivative
        for j in range(natoms):
                rj2 = rj * 1.0
                rj2[j] += dr
                charges2 = getCharges(rj2, natoms, atm, box)
                μ2 = np.sum(charges2 * (rj2[:natoms]))
                dµ[j] = (μ2-μj)/dr
        return dµ
