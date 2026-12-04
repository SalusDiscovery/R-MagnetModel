devtools::load_all()

# 6 mm OD x 6 mm tall N52 cylindrical magnet
mag <- magnet_n52(radius = 0.003, length = 0.006, Br = 1.44)

# 400 nm Cytiva SeraSil-Mag paramagnetic bead
bead <- particle_serasil_400(
  diameter = 400e-9,
  Ms = 4e4,
  chi0 = 0.5,
  regime = "frohlich_kennelly"
)

p <- plot_pull_field(
  magnet = mag,
  particle = bead,
  r_lim = c(-0.012, 0.012),
  z_lim = c(-0.015, 0.015),
  grid_n = 140L,
  n_contours = 14L
)

print(p)
