params = {
    "h_humus": 0.06,        # Mor humus thickness in (m)
    "rho_humus": 100.0,     # Bulk density of the mor (kg m3)
    "frac_L": 0.1,          # Undecomposed litter (L) of mor thickness [0...1]
    "frac_F": 0.2,          # Partly decomposed F of mor thickness [0...1]
    "frac_H": 0.7,          # H of mor thickness [0...1]
    "frac_leaf": 0.5,       # Leafy material from L and F material [0...1]
    "frac_woody": 0.5,      # Woody material from L and F material [0...1]
    "nitrogen": 0.7,        # N contents, branches Skonieczna,et al 2014 unit %
    "lignin": 25.0,         # Lignin contents Kilpeläinen et al. 2003 unit %
    "litterN": 1.2,         # % 
    "pH": 3.4,              # pH according to site fertility (Palviainen et al. 2024)
    "ash": 5.0,             # %
    "enable_peatbottom": 1, # compute bottom peat layer [0/1]
    "enable_peatmiddle": 1, # compute middle peat layer [0/1]
    "enable_peattop": 1,    # compute top peat layer [0/1]
    "C_modif": 1.05,        # modifier for nutrient release to mass release ratio
    "contpara": 100,        # initial concentration in mor layer, gravimetric %
}

initial_states = {
    "L_leaf": 0.,           # leaf litter material storage [kg m-2]
    "L_wood": 0.,           # woody litter material storage [kg m-2]
    "F_leaf": 0.,           # F leafy (leafs and fine root) material storage [kg m-2]
    "F_wood": 0.,           # F woody (branches and coarse roots) material storage [kg m-2]
    "H": 0.,                # Humus material storage [kg m-2]
    "Peat1": 31.8,          # top (0-30 cm) peat storage [kg m-2]
    "Peat2": 47.4,            # middle (30-60 cm) peat storage [kg m-2]
    "Peat3": 47.7,            # bottom (60- cm) peat storage [kg m-2]
}