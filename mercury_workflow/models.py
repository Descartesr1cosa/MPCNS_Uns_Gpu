"""Per-model description shared by the Python driver, the case workflow and the installer."""
MARS_IONS = ("Ar", "CO2", "CO", "C", "H", "N2", "N", "NO", "O", "O2")

MODELS = {
    "Mercury": dict(species=("H", "Na"), export="mercury_export", library="libmercury_gpu.so",
                    headers=("gpu/model.h",), program="MercuryUns",
                    stages={"01_Meshgen": ("generate", "mpcns_pre"), "02_MercuryRun": ("run", "MercuryUns"),
                            "03_MercuryRefine": ("refine", "mpcns_pre"), "04_MercuryRunFine": ("run", "MercuryUns")}),
    "Lunar": dict(species=("H",), export="lunar_export", library="liblunar_gpu.so",
                  headers=("gpu/mesh_data.h", "gpu/lunar_model.h"), program="LunarUns",
                  stages={"01_Meshgen": ("generate", "mpcns_pre"), "02_LunarRun": ("run", "LunarUns"),
                          "03_LunarRefine": ("refine", "mpcns_pre"), "04_LunarRunFine": ("run", "LunarUns")}),
    "Mars": dict(species=MARS_IONS, export="mars_export", library="libmars_gpu.so",
                 headers=("gpu/mesh_data.h", "gpu/mars_model.h"), program="MarsUns",
                 stages={"01_Meshgen": ("generate", "mpcns_pre"), "02_MarsRun": ("run", "MarsUns")}),
}


def model_of_stage(name):
    """01_Meshgen is model independent (returns None)."""
    if name == "01_Meshgen":
        return None
    for model, spec in MODELS.items():
        if name in spec["stages"]:
            return model
    known = sorted({s for spec in MODELS.values() for s in spec["stages"]})
    raise ValueError(f"Expected one of {', '.join(known)}")
