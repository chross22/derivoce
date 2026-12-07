# Package index

## Gradients and distances

The functions here measure how fast a field changes across space,
through depth or over time. They also measure how far each cell lies
from a contour or from the coast. A front is located by the size of the
change rather than by the value of the field. The gradient is what finds
it.

- [`distance_to_contour()`](https://camilleross.org/derivoce/reference/distance_to_contour.md)
  : Distance to a contour of a covariate
- [`distance_to_isobath()`](https://camilleross.org/derivoce/reference/distance_to_isobath.md)
  : Distance to isobaths
- [`distance_to_shore()`](https://camilleross.org/derivoce/reference/distance_to_shore.md)
  : Distance to the nearest shoreline
- [`horizontal_gradient()`](https://camilleross.org/derivoce/reference/horizontal_gradient.md)
  : Horizontal spatial gradient of a covariate
- [`temporal_gradient()`](https://camilleross.org/derivoce/reference/temporal_gradient.md)
  : Temporal gradient of a covariate
- [`vertical_gradient()`](https://camilleross.org/derivoce/reference/vertical_gradient.md)
  : Vertical temperature gradient

## Flow and density

Quantities are derived from velocity and density fields by textbook
formulas. They cover how fast the flow is, how strongly it is deformed,
how energetic it is and how strongly the water column is stratified.

- [`buoyancy_frequency()`](https://camilleross.org/derivoce/reference/buoyancy_frequency.md)
  : Buoyancy frequency between two depths
- [`current_speed()`](https://camilleross.org/derivoce/reference/current_speed.md)
  : Current speed from velocity components
- [`eke()`](https://camilleross.org/derivoce/reference/eke.md) : Eddy
  kinetic energy
- [`flow_deformation()`](https://camilleross.org/derivoce/reference/flow_deformation.md)
  : Vorticity, divergence, strain and Okubo-Weiss from velocity
  gradients
- [`potential_density()`](https://camilleross.org/derivoce/reference/potential_density.md)
  : Potential density of seawater

## Time treatments

The functions here ask about the same field over a different window. A
covariate can be lagged by calendar units, integrated over a span,
summarised over a rolling window, or expressed as an anomaly.

- [`box_anomaly()`](https://camilleross.org/derivoce/reference/box_anomaly.md)
  : Anomaly of a covariate averaged over a box
- [`cell_anomaly()`](https://camilleross.org/derivoce/reference/cell_anomaly.md)
  : Anomaly of a covariate against each cell's own history
- [`integrate_covariate()`](https://camilleross.org/derivoce/reference/integrate_covariate.md)
  : Time-integrated covariate
- [`lag_covariate()`](https://camilleross.org/derivoce/reference/lag_covariate.md)
  : Lagged covariate values
- [`rolling_covariate()`](https://camilleross.org/derivoce/reference/rolling_covariate.md)
  : Rolling summary of a covariate over a trailing window

## Indices and metadata

Regional series are assembled from the covariates above. The EML pieces
that travel with them are built to match.

- [`derived_indices()`](https://camilleross.org/derivoce/reference/derived_indices.md)
  [`print(`*`<derivoce_index_table>`*`)`](https://camilleross.org/derivoce/reference/derived_indices.md)
  : Regional indices this package can derive
- [`eml_attributes()`](https://camilleross.org/derivoce/reference/eml_attributes.md)
  : Describe derived columns as EML metadata
- [`eml_col_classes()`](https://camilleross.org/derivoce/reference/eml_col_classes.md)
  : Column classes for EML, in the order the attributes are given
- [`eml_custom_units()`](https://camilleross.org/derivoce/reference/eml_custom_units.md)
  : Declarations for the units EML does not know
- [`index_series()`](https://camilleross.org/derivoce/reference/index_series.md)
  : Pull a per-time-step index back out as a series

## Experimental

These functions involve method choices or tuning that have not been
validated against a reference. Each help page gives the reason under
“Experimental”. The first call of a function in a session prints a
one-line note. Arguments and results may change between releases.
Improvements are welcome.

- [`experimental_functions()`](https://camilleross.org/derivoce/reference/experimental_functions.md)
  : Functions whose methods are not yet settled

### Coherent structures and fronts

- [`detect_eddies()`](https://camilleross.org/derivoce/reference/detect_eddies.md)
  : Find eddies as objects rather than as a field
- [`distance_to_eddy()`](https://camilleross.org/derivoce/reference/distance_to_eddy.md)
  : Distance to the nearest eddy
- [`distance_to_front()`](https://camilleross.org/derivoce/reference/distance_to_front.md)
  : Distance to the nearest front
- [`front_frequency()`](https://camilleross.org/derivoce/reference/front_frequency.md)
  : How often a place is frontal
- [`fsle()`](https://camilleross.org/derivoce/reference/fsle.md) :
  Finite-Size Lyapunov Exponent
- [`ftle()`](https://camilleross.org/derivoce/reference/ftle.md) :
  Finite-Time Lyapunov Exponent
- [`residence_time()`](https://camilleross.org/derivoce/reference/residence_time.md)
  : How long water stays in a place

### Time series

- [`decompose_covariate()`](https://camilleross.org/derivoce/reference/decompose_covariate.md)
  : Split a covariate into trend, seasonal cycle and what is left
- [`marine_heatwave()`](https://camilleross.org/derivoce/reference/marine_heatwave.md)
  : Marine heatwaves and cold spells

### Mixing and stratification

- [`eady_growth_rate()`](https://camilleross.org/derivoce/reference/eady_growth_rate.md)
  : Eady growth rate of baroclinic instability
- [`water_mass_fraction()`](https://camilleross.org/derivoce/reference/water_mass_fraction.md)
  : Water-mass fraction from two endmembers

### Named regions and sections

- [`eastern_gom_box()`](https://camilleross.org/derivoce/reference/eastern_gom_box.md)
  : The eastern Gulf of Maine box
- [`eastern_gom_salinity()`](https://camilleross.org/derivoce/reference/eastern_gom_salinity.md)
  : Eastern Gulf of Maine salinity index
- [`northeast_channel_inflow()`](https://camilleross.org/derivoce/reference/northeast_channel_inflow.md)
  : Northeast Channel inflow
- [`scotian_shelf_inflow_section()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow_section.md)
  [`northeast_channel_section()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow_section.md)
  : Endpoints of the named sections
- [`scotian_shelf_inflow()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow.md)
  : Scotian Shelf inflow at Cape Sable
- [`section_transport()`](https://camilleross.org/derivoce/reference/section_transport.md)
  : Volume transport across a section
