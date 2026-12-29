# Methods and their sources

This file lists the methods and their implementation, the data with their origin, and the
sources, which the code names like `(ref. Turek2006)`.

## Methods

Files without a directory are in that of the row above.

### Physics and solver

| Method | Code | Implementation | Checked by |
|---|---|---|---|
| Weak forms and basis functions on simplices, orders 1 and 2 | `weakform-fem/src/basis.rs`, `assembly.rs` | which products are computed once | `monomials_are_integrated_exactly`, `space_converges_with_quadratic_elements`, `manufactured.rs` |
| Edge elements | `basis.rs` | - | `edge_functions_have_unit_circulation`, `edge_elements_converge` |
| Quadrature | `quadrature.rs` | degree | `monomials_are_integrated_exactly` |
| Exact derivatives of all equations | `weakform-symbolic/src/graph.rs` | - | `derivatives_match_finite_differences` |
| Interpolation in tables | `weakform-symbolic/src/table.rs` | - | `curves_are_smooth_and_do_not_overshoot` |
| Newton's method with damping | `weakform-fem/src/solve.rs` | when to stop, when to keep a Jacobian, earlier steps improve only those with an old or incomplete Jacobian, slope of the energy as a measure where the Jacobian is symmetric, fewer trials of the damping where it is incomplete | `iterations_for_a_pressure_do_not_grow`, `strong_saturation_is_no_obstacle`, `steps_double_the_correct_digits` |
| Unknowns inside of cells, such as plastic strains | `weakform-fem/src/local.rs`, `weakform-linalg/src/condensation.rs` | found from the equations alone, whatever the physics; they stay in the system where they make the others much stiffer; a cell that finds no solution keeps the values of the last step | `equations_inside_of_cells_are_solved_there`, `groups_are_eliminated_exactly`, `groups_stay_where_they_cannot_be_eliminated` |
| Materials with a memory | `weakform-model/src/state.rs` | values at the points of integration (`weakform-fem/src/samples.rs`), one near each corner for plastic strains alone and those of all other terms for laws of the user; laws are formulas of the user, integrated with one step backwards where they refer to the last step; the averaged strain of the example is an equation of the user | `materials_remember`, `materials_stay_in_the_range_of_their_law`, `points_give_linear_functions`, `cracks_do_not_depend_on_the_mesh` |
| Stationary solutions by steps in time | `transient.rs` `solve_gradually`, `stabilized.rs` `delay` | local steps, growth of the steps | `drag_and_lift_of_cylinder_match_benchmark` |
| Steps in time of second order with error control | `transient.rs` | growth by at most 2; errors are root mean squares weighted by the squares themselves and relative to changes, so that neither idle regions nor the zero of a unit matter; new start where an error does not depend on the step | `time_steps_converge_with_second_order`, `adaptive_steps_control_the_error`, `accuracy_in_time_does_not_depend_on_what_does_not_change`, `a_sudden_change_starts_a_new_solution` |
| Events between two steps (bounds by interval arithmetic) | `signals.rs`, `weakform-symbolic/src/bounds.rs` | steps end at peaks above a tenth of the range of an expression of the time | `short_events_are_not_missed`, `bounds_contain_all_values_and_get_close_to_them` |
| Space without end around a model (symmetric coupling, integrals of touching triangles, elliptic integrals, rings) | `exterior/`, `weakform-model/src/exterior.rs` | the flux at the surface is eliminated, which leaves a dense symmetric block; symmetry planes are found and their images are integrated; graded points for lines, division of close pairs | `harmonics_leave_a_ball`, `potentials_leave_a_ball_around_an_axis`, `mirrors_replace_the_other_half`, `slopes_are_known_outside`, `magnets_attract_each_other_in_empty_space`, `fields_continue_outside` |
| Eigenvalues | `eigen.rs` | size of the blocks, start vectors | `eigenvalues.rs` |
| Rigid boundaries and loads at a distance | `weakform-model/src/remote.rs` | strength of the springs, twice of what is needed | `loads_act_at_a_distance`, `moments_twist_a_bar` |
| Bolts | `weakform-model/src/bolt.rs` | shortening as a strain without stress along the whole shank, with the force as the load on it | `bolts_pull_with_their_preload` |
| Fatigue (Basquin, Goodman, Smith, Watson and Topper) | `weakform-model/src/fatigue.rs` | equivalent stress with the sign of the pressure, limits | `stresses_shorten_the_life` |
| Loads at which structures buckle (inner product with the stiffness) | `weakform-physics/src/buckling.rs`, `eigen.rs` | when and how far the search moves to the first factor | `columns_buckle`, `plates_buckle`, `shells_buckle` |
| Oscillations as complex systems (preconditioner) | `harmonic.rs` | formulas are split into their real and imaginary parts exactly (`weakform-symbolic/src/complex.rs`); a coupled problem that does not oscillate itself has a field for each part | `formulas_have_two_parts`, `products_with_the_unit_are_later`, `stresses_contain_the_losses_of_a_material`, `damped_bar_follows_its_resonance` |
| Influence of errors on a result | `adjoint.rs` | - | `the_influence_predicts_changes`, `cells_become_small_where_shocks_matter` |
| Error indicators and choice of cells | `refine.rs`, `weakform-model/src/refinement.rs` | when to stop | `adaptive_refinement_restores_the_order` |
| Sizes from second derivatives | `adapt.rs` | limits of ratios | `new_meshes_resolve_thin_layers_with_few_cells` |
| Transfer between meshes | `refine.rs` | projection only where cells were refined | `solutions_are_transferred_exactly`, `fields_are_transferred_between_unrelated_meshes` |
| Forces from the stress around a body | `assembly.rs` | - | `magnetic_fields_pull_at_wires`, `electric_fields_pull_at_electrodes` |
| Contact between moving surfaces | `meeting.rs`, `weakform-physics/src/contact.rs` | same points for both sides, on the one with smaller facets | `forces_balance_in_a_partly_open_press_fit`, `a_ring_is_shrunk_onto_a_shaft`, `a_rubber_ring_rolls_between_plates`, `blocks_that_are_pressed_together_vibrate_like_one` |
| Direct solver | `weakform-linalg/src/direct.rs`, `dense.rs` | alternating scaling of rows and columns; unknowns without a pivot become zero; symmetric matrices without exchanges as long as pivots allow; when single precision is worth it, and the check whether it suffices | `solves_saddle_point_systems`, `symmetric_matrices_need_half_of_the_memory`, `unknowns_without_pivot_are_delayed`, `solves_systems_with_extreme_units`, `corrected_factors_have_single_precision`, `the_smallest_suitable_factors_are_found` |
| Order of elimination | `ordering.rs` | size of undivided parts | `order_is_a_permutation_even_if_disconnected` |
| Separators of graphs | `separator.rs` | effort, largest part, order in which vertices are merged | `a_grid_is_divided_along_its_short_side` |
| Matrix products | `weakform-kernels/src/product.rs` | sizes of the tiles | `products_match_the_definition` |
| Iterative solver | `gmres.rs` | length before a restart | `solves_nonsymmetric_system` |
| Incomplete factorizations | `ilu.rs`, `block_ilu.rs` | - | `ilu_is_exact_without_fill_in`, `chains_of_blocks_are_solved_exactly` |
| Multigrid by groups of nodes | `multigrid.rs` | choice of the groups | `iterations_hardly_depend_on_the_size` |
| Multigrid from quadratic to linear elements | `solve.rs` | - | `iterations_for_a_pressure_do_not_grow` |
| Overlapping parts and coarse corrections | `schwarz.rs`, `overlay.rs`, `two_level.rs` | - | `a_single_part_is_exact_and_many_converge`, `coarse_correction_saves_iterations` |
| Preconditioner for edge elements | `edges.rs` | potentials in floating conductors are relative to one place | `induced_currents_in_a_solid_block`, `a_conductor_that_floats_in_air_needs_one_jacobian` |
| Fits and optimization without slopes | `weakform-optimize` | steps and when to stop | `follows_a_curved_valley`, `respects_limits`, `fits_a_decay_and_tells_the_uncertainty`, `uncertainties_survive_jumps` |
| Incompressible flow, quadratic velocity | `weakform-physics/src/flow.rs` | strength of the stabilization | `flow_behind_grid_converges`, `decaying_vortices_match_exact_solution` |
| Incompressible flow, linear elements and control volumes | `stabilized.rs` | factor 9 for diffusion; the error of the balance of momentum acts for the time to pass the cell along the flow, but across it only for that of its thinnest direction; factor 0.1 for the resistance to a divergence | `linear_flow.rs`, `linear_elements_lose_little_energy_around_a_bend` |
| Flow with control volumes | `volumes.rs`, `weakform-fem/src/control.rs` | the flow through faces from the equations of the elements; where substances and heat are spread to avoid new extremes | `volumes_conserve_what_they_carry`, `volumes_carry_no_more_than_there_is`, `linear_flow.rs` |
| Turbulence with one equation | `turbulence.rs` | no terms for transition | `one_equation_converges`, `friction_of_a_plate_matches_reference` |
| Turbulence with two equations | `frequency.rs`, `turbulence.rs` | logarithm includes the distance from the wall | `energy_and_dissipation_converge`, `limited_shear_stress_converges` |
| Walls and heat in turbulent flow | `turbulence.rs` | constants of the profile, fitted to 3 % | `velocity_follows_the_law_of_the_wall`, `turbulent_flow_takes_heat_from_walls` |
| Compressible flow | `compressible.rs` | viscosity at shocks, which follows the size of the cell in each direction and fades at jumps of the pressure below a tenth; penalty of 20 | `shock_tube_approaches_exact_solution`, `oblique_shock_has_exact_strength`, `a_plate_at_rest_warms_a_fast_gas` |
| Compressible flow with control volumes | `compressible.rs`, `weakform-fem/src/{control,division,moved}.rs` | parts of flat cells that belong to each volume, gradually from equal ones to blocks below a ratio of height and length of 0.45; points inside of flat tetrahedra; ways along layers around curved walls by the distance from the wall; limit for slopes away from shocks, where differences below a tenth of the values may cause new extremes; the smaller one of the linearized change of the pressure and the actual one; velocities through a face brought together in slow gas only as far as the pressure changes by less than a tenth in a volume; walls exact for pressures that change linearly also between equal volumes and blocks, up to the same change of the pressure; slopes from the state as far behind a volume as the other one is ahead, as pressure and velocity linearized at a shock let it disturb the gas ahead; no slopes where the pressure changes by more than a fifth through a face; where the contact is left out of the flux; bounds that keep density and pressure positive; pressure on ring sectors from the faces around a volume | `compressible.rs`, `volumes_capture_shocks_in_front_of_blunt_bodies`, `standing_shocks_stay_straight`, `a_plate_at_rest_warms_a_fast_gas`, `a_gas_around_a_ball_stays_at_rest`, `a_moving_mesh_does_not_disturb_wind`, `slow_gas_follows_a_bent_wall`, `slow_gas_flows_around_a_cylinder_without_loss`, `volumes_in_layers_are_blocks`, `balances_at_surfaces_are_exact_for_linear_fluxes` |
| Turbulence in a gas | `gas_turbulence.rs` | turbulent Prandtl number as in liquids | `turbulence_slows_a_supersonic_gas_at_a_cold_plate`, `scripts/validate.py` |
| Openings of a gas | `compressible.rs` `add_gas_opening` | gas that enters at a given pressure has it as total pressure, from the normal velocity inside; a reservoir takes no gas back | `openings_of_a_gas_follow_its_waves` |
| Mesh of its own for a gas | `gas_mesh.rs`, `weakform-fem/src/{overlap,meeting}.rs`, `weakform-mesh/src/common.rs` | both sides are integrated at the same points of the common parts of cells and facets, together with all other equations; other physics know mean values of the gas; moving meshes are smoothed separately and follow the same solids | `substances_use_the_mesh_of_the_gas`, `a_piston_compresses_a_gas_in_a_cylinder`, `meshes_at_the_same_place_exchange_everything`, `heat_passes_between_meshes_at_a_wall`, `gas_has_a_mesh_of_its_own_along_a_curved_wall` |
| Mixtures of gases | `mixture.rs`, `compressible.rs` | with properties of their own: slopes of the temperature instead of the density, and a contact that is weighted with the outer waves, so that layers between gases of equal temperature and pressure stay undisturbed; sound with the ratio of the heat capacities of each state | `gases_carry_substances`, `different_gases_mix_and_push_each_other` |
| Heat capacities of gases that depend on the temperature | `caloric.rs` | energy from a table, temperature by a fixed number of Newton iterations within the formulas; waves at openings with the capacities at one temperature | `heat_capacities_of_gases_vary` |
| Moving meshes | `moving.rs` | strength for small cells; strength that grows without limit as cells are squeezed | `a_mesh_makes_way_for_a_flap`, `a_moving_mesh_does_not_disturb_wind`, `beam_behind_cylinder_matches_benchmark` |
| Two fluids | `phase_field.rs` | mobility, cells per thickness | `surface_tension_compresses_drops`, `drops_meet_walls_at_an_angle` |
| Flow through and along porous solids | `porous.rs` | coefficient of 1 at the surface | `loaded_soil_settles_while_water_leaves` |
| Large strains and rubber | `large_strain.rs`, `rubber.rs` | terms of the exponential | `stretched_rubber`, `rubber_stretches_without_a_change_of_volume` |
| Plasticity, creep and relaxation | `plasticity.rs`, `large_strain.rs` | six terms of the logarithm | `tube_yields_from_the_inside`, `metal_yields_far` |
| Directional and piezoelectric solids | `anisotropic.rs` | - | `materials_depend_on_the_direction`, `electric_fields_deform_ceramics` |
| Plates and shells | `plate.rs`, `shell.rs` | factors for the shear stiffness | `thin_plates_bend_without_locking`, `a_ring_bends_however_thin_it_is`, `a_cap_agrees_with_a_solid` |
| Melting | `heat.rs` | - | `ice_melts_from_a_warm_wall` |
| Heat radiation | `view.rs` | choice of the rays, union of neighbors in large models | `squares_of_a_cube_see_known_parts`, `long_cylinders_see_each_other` |
| Magnetic fields | `magnetic.rs`, `field_stress.rs` | strength of the condition for what nothing else determines, one unknown value of the gauge on each floating conductor | `magnetic_field_of_solenoid`, `oscillating_field_decays_with_skin_depth` |
| Losses in magnetic cores (hysteresis in time, with a rate to the power of one) | `weakform-model/src/core_loss.rs` | sum over the axes for fields that turn | `cores_lose_energy`, `turning_fields_heat_cores` |
| Coils and solid conductors in circuits | `weakform-model/src/coil.rs`, `border.rs` | accuracy of the reactions to single unknowns | `coils_follow_their_circuits`, `currents_crowd_in_solid_conductors`, `coils_in_three_dimensions` |
| Turning parts and poles of machines | `weakform-fem/src/turning.rs`, `weakform-physics/src/turning.rs` | strength of the correction of the flux | `a_turning_magnet_feels_the_field`, `one_pole_stands_for_the_machine`, `a_field_brakes_a_turning_conductor`, `turning_magnets_induce_a_voltage` |
| Electromagnetic and acoustic waves | `waves.rs` | strength of the layers | `oblique_waves_are_not_reflected`, `layers_absorb_pulses_of_all_directions` |
| Files with results | `weakform-fem/src/output.rs` | - | - |
| Thermoelectric currents | `weakform-model/src/physics.rs` | - | `currents_carry_heat_in_thermoelectric_materials` |
| Ions | `species.rs` | - | `ions_gather_where_their_energy_is_low` |
| Reactions at electrodes, concentrated electrolytes | `electrochemistry.rs`, `weakform-model/src/electrolyte.rs` | limits of the exponential function, first potentials | `porous_electrodes_share_a_reaction`, `currents_need_a_difference_in_concentration`, `oxygen_limits_corrosion` |
| Diffusion in particles of electrodes | `electrochemistry.rs` `Spheres` | seven points along the radius | `particles_run_empty`, `lithium_moves_through_a_cell` (against own finite volumes) |
| Ports of waveguides | `weakform-model/src/port.rs` | recognition of the shape from the mesh | `ports_give_the_exact_transmission`, `ports_fit_round_waveguides` |
| Waves far from antennas | `weakform-model/src/far_field.rs` | number of directions in the search for the largest value | `dipoles_radiate_into_the_distance`, `antennas_have_their_directivity` |
| Sizes of cells at walls | `weakform-model/src/sizing.rs` | numbers of cells for each accuracy | `waves_limit_the_size` |

### Geometry and meshes

| Method | Code | Implementation | Checked by |
|---|---|---|---|
| Rational spline curves and surfaces | `weakform-geometry/src/spline.rs` | largest degree | `rational_curve_is_a_circle`, `derivatives_match_differences` |
| Closest points of curves and surfaces by Newton's method | `spline.rs` `project`, `patch.rs` `project` | starts at samples, fallback to first order where the second order step is unsafe | `rational_curve_is_a_circle`, `distances_agree_with_the_closest_point`, `projection_does_not_depend_on_the_knots` |
| Curvature of surfaces from both fundamental forms | `spline.rs` `curvature_radius` | - | `derivatives_match_differences` (derivatives only) |
| Conformal charts of cylinders, cones and spheres | `weakform-geometry/src/chart.rs` | chart of the torus (integration of the metric), charts of patches with one or two poles, step of 1e-4 at poles | `charts_are_inverted_and_preserve_angles`, `a_surface_between_two_poles_is_like_a_ball` |
| Untwisted parameters of swept pipes | `weakform-geometry/src/patch.rs` `Twist` | piecewise linear shift of the parameter around the surface | `coordinates_do_not_wind_around_a_tube` |
| Repair of gaps between faces | `weakform-geometry/src/repair.rs` | merging of vertices and edges within a tolerance, which is increased in several attempts | `gaps_between_faces_are_closed`, `edges_may_end_within_others`, `openings_are_closed_and_named`, `narrow_faces_vanish` |
| Hashing of numbers of vertices, edges and faces | `weakform-geometry/src/hash.rs` | combination of several numbers by rotations | `neighboring_keys_are_spread` |
| Exact geometric predicates | `weakform-mesh/src/predicates.rs` | one generous error bound for all tests, a single exact stage instead of several adaptive ones | `signs_follow_the_conventions`, `degenerate_and_nearly_degenerate_cases_are_exact` |
| Delaunay triangulation by insertion | `delaunay2.rs`, `delaunay3.rs` | cavities are cut back at walls and until all new cells are positive | `degenerate_grid_is_tetrahedralized` |
| Search for the cell around a point | `delaunay3.rs`, `locate.rs` | order of the faces; a tree of boxes after a number of steps | `points_are_found_from_any_start` |
| Order of insertion | `delaunay3.rs` `insertion_order` | number of rounds | - (speed only) |
| Refinement of surfaces | `surface.rs` | limits 0.72 and 1.3 for radius over size and shortest side, exception for tiny triangles, points at middles of triangles as a fallback | `spheres`, `tori`, `cones`, `splines_and_swept_curves` |
| Recovery of the boundary | `volume.rs` `embed`, `recover.rs` | first refinement of the surface, then flips; limits for rounds, rings and changes; choice by the number of crossings | `a_triangle_between_flat_cells_is_recovered`, `faces_can_touch_tangentially` |
| Refinement of volumes | `volume.rs` `fill` | limits 0.75 and 2.0 | `plate_with_hole`, `spheres` |
| Shape quality of tetrahedra | `optimize.rs` `quality` | - | `box_has_expected_volume_and_topology`, exact geometry |
| Improvement by swapping and smoothing | `optimize.rs` | limits 0.6 and 0.15, extra vertices on edges of flat cells, fans instead of all triangulations of a ring | `thin_and_sharp_parts` |
| Laplacian smoothing in the plane | `sketch.rs` `smooth` | only moves that do not make the worst triangle worse | `domains_share_an_interface` |
| Division at the longest edge | `refine.rs` | straightening of edges of squeezed cells | `refinement_is_local_and_keeps_the_quality`, `repeated_refinements_refer_to_the_original_mesh` |
| Metrics for sizes that depend on the direction | `metric.rs` | - | `eigenvalues_restore_the_matrix`, `intersections_allow_no_larger_sizes`, `cells_are_regular_in_their_own_metric` |
| Remeshing by replacing cavities | `remesh.rs` | limits of lengths (√2 and 0.55), of quality and of angles; number of rounds | `boxes_become_finer_and_coarser`, `cells_follow_layers`, `solids_remain_round` |
| Curved cells of second order | `curved.rs` | validity is only checked at a lattice of points, not proven; limit 0.2 | `a_bent_triangle_has_the_area_under_the_parabola`, `bent_edges_inside_a_box_keep_its_volume` |
| Quadrature for curved cells and facets | `curved.rs` | - | same tests |
| Layers of cells at walls | `layers.rs` | springs with a stiffness of the inverse square of the length; limits; thinner layers where there is no room | `a_channel_gets_layers_at_its_walls`, `a_box_gets_layers_at_adjacent_walls`, `layers_follow_curved_walls` |
| Extruded and turned meshes | `sweep.rs` | order of vertices along a given direction | `layers_have_the_right_volumes`, `turned_solids_are_round` |
| Boxes of tetrahedra | `generate.rs` | - | `box_has_expected_volume_and_topology` |
| Sizes from walls, gaps and details | `automatic.rs` | a first mesh gives the thickness of walls and gaps and the size of domains; cells are compared with equal layers by the error of the slope of a parabola | `thin_walls_get_enough_cells`, `cells_are_compared_with_equal_layers`, `the_number_of_cells_stays_within_its_limit` |
| Growth of sizes with the distance | `size.rs` | linear growth with the distance from small features; tree of sources | `the_tree_finds_the_smallest_size` |
| Distance from walls | `distance.rs` | boxes of facets instead of points | `distances_in_a_box` |
| Wrapping of open or crossing surfaces | `wrap.rs` | cubic lattice of six tetrahedra per cube; limits | `round_shapes_with_holes_are_closed`, `torn_and_crossing_faces_do_no_harm` |
| Periodic meshes | `repeat.rs` | points of both boundaries are matched by translation | `periodic_meshes_stay_periodic`, `opposite_sides_get_the_same_triangles` |
| Boolean operations on solids | `weakform-solids/src/combine.rs`, `join.rs` | twelve directions of rays, places that tell where a face is, cuts of closed surfaces away from contacts, merging of vertices, removal of edges with the same plane face on both sides, tolerances | `round_shapes`, `parts_of_a_round_body`, `holes_and_cavities`, `rounded_corners_end_in_a_plane` |
| Intersection of surfaces | `weakform-solids/src/intersect.rs` | seeds, control of steps, recognition of lines and ellipses, secant steps with halving every third time | `round_shapes`, `edges_can_be_hyperbolas` |
| Areas between curves on surfaces (spread of points) | `weakform-solids/src/region.rs`, `weakform-dxf/src/regions.rs` | paths with bends that avoid corners | `round_shapes`, `regions_follow_from_loose_curves` |
| STEP files | `weakform-step` | names from products, tolerance from the file | `topology_and_units_are_read`, `curved_surfaces_are_read` |
| STL files (inside or outside) | `weakform-stl` | angles of 5 and 30 degrees for common faces and names | `closed_surfaces_become_bodies_and_cavities`, `thin_triangles_become_faces` |
| Polyhedral meshes of OpenFOAM | `weakform-foam`, `divide.rs` | cells and faces are divided from a corner that follows from a fixed order without a pattern; those that are not convex, or whose worst part gets four times better, from their middle | `polyhedra_with_different_faces_are_read`, `layers_between_empty_patches_are_planar`, `faces_may_lie_in_the_same_plane` |
| MSH files | `weakform-msh` | quadrilaterals, hexahedra, prisms and pyramids are divided like other polyhedra | `solids_are_read`, `curved_cells_are_read`, `cells_of_other_shapes_are_divided` |
| DXF files | `weakform-dxf` | tolerances | `regions_follow_from_loose_curves`, `blocks_repeat_in_rows_and_columns` |

## Data

| Value | Used for | Reference | Details |
|---|---|---|---|
| Constants of physics | everywhere | CODATA | the permeability of vacuum is the exact one from before 2019, which differs by less than 1e-9 |
| Constants of the turbulence models | flow | usual constants | closure constants of the models; `turbulence_order.rs` states the equations a second time and compares |
| Flow around a cylinder: drag 5.5795, lift 0.010619 | `drag_and_lift_of_cylinder_match_benchmark` | values usually quoted for this benchmark | benchmark 2D-1 at a Reynolds number of 20, coefficients of the whole cylinder |
| Convection in a cavity | `natural_convection_matches_benchmark` | values usually quoted for this benchmark | mean Nusselt numbers 1.118, 2.245 and 4.522 at Rayleigh numbers of 1e3, 1e4 and 1e5, Prandtl number 0.71 |
| Cavity with a moving lid, Reynolds number 5000 | `fast_flow_in_cavity_matches_benchmark` | Erturk2005 | horizontal velocity on the vertical middle line, table 6, computed on 601 x 601 points |
| Exact flow behind a grid | `flow_behind_grid_converges` | exact solution of Kovasznay | satisfies the equations, checked by the test |
| Friction of a plate in turbulent flow at Mach 2 and 5 | `scripts/validate.py` with `validation/supersonic_plate.model`, `turbulence_slows_a_supersonic_gas_at_a_cold_plate` | NasaTurbulence2026 | case 2DZPH, results of the program CFL3D with the same model on 545 x 385 points, given over the Reynolds number of the lost momentum |
| Shock that separates a laminar layer from a plate at Mach 2 | `scripts/validate.py` with `validation/shock_at_plate.model` | Hakkinen1959 for the measurements, Lui2022 with a computation by Lusher, Kumar2025 with one by Katzer | figure 6(b), pressure ratio 1.40, Reynolds number 2.96e5. The measured pressure is met within 1.2 %. The layer separates at 1.50 in and attaches at 2.38 in. Published computations of the same laminar flow do not agree better than that: 1.55 and 2.39 in by Lusher, 1.50 and 2.32 in by Katzer, read from the plots. The measured part is shorter, 1.7 to 2.2 in, and the friction behind it exceeds that of a laminar plate. Lui2022 finds such differences as well and cites other computations with them. The cause is not known. Finer cells, `method = elements` and another temperature in the law of Sutherland move the places by less than 0.05 in |
| Shock that separates a laminar layer from a plate at Mach 2.15 | `scripts/validate.py` with `validation/shock_at_plate.model` | Bugeat2022 with the measurements by Degrez and others; VilaPerez2021 | shock at 30.8°, Reynolds number 1e5 up to the place where it would reach the plate, which is the unit of length here. The measured pressure is met within 2 %. The layer separates at 0.757 and attaches at 1.228, measured are 0.78 and 1.28. Published computations give 0.788 and 1.286 (Bugeat2022) or 0.790 and 1.210 (VilaPerez2021, read from the plot). Finer cells, `method = elements` or friction for air at 288 K instead of 157 K outside change the places by less than 0.01. Ahead of the shock, the friction agrees within 0.5 % with that plotted in Savarino2026. Without friction, the shock meets the plate where it should within 0.002. A shock at 31.1° moves the places to 0.695 and 1.282, so an angle less than 0.1° larger gives the measured length. The rest of the difference, a shift by 0.04 along the plate, is not explained |
| Shock too weak to separate that layer | `scripts/validate.py` with `validation/shock_at_plate.model` | Hakkinen1959 | figure 6(a), pressure ratio 1.20, Reynolds number 2.84e5. The pressure agrees within 2 %. The layer stays attached, with the least friction at 1.9 in as measured. The friction differs by 10 % of its largest value and is only printed: ahead of the shock, the measured one is lower than that of a laminar plate |
| Shock tube | `shock_tube_approaches_exact_solution` | exact, case of Sod | exact solution of the equations of a gas |
| Beam behind a cylinder, 2.27e-5 m and 8.209e-4 m | `beam_behind_cylinder_matches_benchmark` | Turek2006 | stationary case FSI1, displacement of the tip along and across the flow |
| Beam bent by its weight, -7.187e-3 m and -66.10e-3 m | `a_flap_bends_under_its_weight` | Turek2006 | stationary case CSM1, displacement of the tip along and across the beam. The material law there is that of St. Venant and Kirchhoff |
| Beam swinging in a flow: tip, drag, lift and frequencies | `scripts/validate.py` with `examples/flutter.model` | Turek2006 for the setup, Turek2010 for the results | case FSI3, finest results of method 3 in table 3. Its movements and mean drag are met within 1 %, the swings of drag and lift within 1.3 %. No uncertainty is stated, but the finest results of method 1 differ by up to 2.5 % |
| Rising bubble: height, speed and shape | `scripts/validate.py` with `examples/bubble.model` | Hysing2009 | first case, results of the first group on its finest mesh. Circularity is that of a sharp interface there |
| Turbulent flow over a step, 6.26 ± 0.10 heights until it touches the floor again | `scripts/validate.py` with `validation/backward_step.model` | NasaTurbulence2026 with the measurement by Driver and Seegmiller and a computation | computed 6.20, the same with cells half as large around the edge. NASA gives 6.07 for the same model of turbulence, without a study of the mesh, which the website calls "representative, but not truth". The velocity follows that of NASA within 4 % of its largest value |
| Airfoil NACA 0012 at 10°: lift 1.0787, drag 0.01227 | `scripts/validate.py` with `validation/airfoil.model` | NasaTurbulence2026, rule of Prandtl and Glauert | limits of three programs for fine meshes with the same model of turbulence, Reynolds number 6 million. The lift of 1.0910 there is that at Mach 0.15, multiplied here by √(1 - 0.15²) for a flow without compression. The lift agrees within 0.2 %. The drag is 2.6 % too small with this mesh, 2.1 % with finer layers |
| The same in a gas at Mach 0.15: lift 1.088 to 1.092, drag 0.01226 to 0.01228, part of friction 0.0062 | `scripts/validate.py` with `validation/airfoil_in_gas.model` | NasaTurbulence2026 | same limits, which are for this Mach number |
| Flux density between a coil and a plate with a hole | `scripts/validate.py` with `validation/plate_with_hole.model` | Compumag2026 | TEAM problem 7, values measured at 50 and 200 Hz as given with the description of the problem. The measured current densities at the surfaces are not compared: with the published labels, the two surfaces seem to be exchanged and the phases shifted by 90°. The flux density differs by 1.5 to 2.1 % of the largest value at 50 Hz and by 3.1 to 4.7 % at 200 Hz, on other meshes by up to 1 % less or more. At 200 Hz, a constant shift of the phase by 3° removes half of it, at 50 Hz there is none. No uncertainty is stated |
| Flux density in steel plates around a coil | `scripts/validate.py` with `validation/steel_plates.model` | Compumag2026 | TEAM problem 13 with 1000 ampere-turns, values given with the description of the problem, means of the measurements with gaps of 0.47 and 0.52 mm, which differ by 0.9 % of the largest value from each other. The model has 0.5 mm and differs by 1.3 %, with smaller cells by 1.2 % |
| Induction motor at four speeds: torque, voltage and losses | `scripts/validate.py` with `validation/induction_motor.model` | Compumag2026 | TEAM problem 30 with three phases, exact values given with the description of the problem. A separate solution by harmonics gives the same with air around the stator. Published voltages are root mean squares of one turn |
| Lithium-ion cell discharged at three currents: voltage and capacity | `scripts/validate.py` with `examples/battery.model` | Marquis2019 for the cell and the results, Marquis2020 for its electrolyte and the voltages of its electrodes | curves of the full model in figure 2, solved on a coarse mesh there. They do not follow from the printed data alone: the reaction at the positive electrode is faster by 2.0501, the ratio of the largest concentrations, and its voltage is that of a filling 1.062 times as large. With both, a separate solution by finite volumes on the mesh of the publication gives the same curves within 0.5 mV (root mean square) and the same capacities within 0.01 %. Finer meshes lower the capacity by up to 1 % |
| Loads at which plates and cylinders buckle | `plates_buckle`, `shells_buckle` | usual formulas | factors 4 and 9.34 for supported square plates under compression and shear; the formula for a cylinder leaves out the disturbance at its ends |
| Contact of a ball and a plane | `a_ball_is_flattened_on_a_plate` | formulas of Hertz | formulas for the radius of the contact and the largest pressure |
| Waves scattered by a ball of glass | `a_ball_scatters_waves` | series of Mie | series for a permittivity of 4 and a circumference of 1.5 wavelengths, summed with a separate script, which gives the same for scattering and extinction |
| Drag of an array of cylinders, 51.53 | `slow_flow_through_an_array_of_cylinders` | value usually quoted, by Sangani and Acrivos | square array. The drag is a multiple of viscosity and mean velocity |
| Drag of an array of spheres | `spheres_in_a_cubic_array_resist_a_flow` | value usually quoted, by Zick and Homsy | simple cubic array. The spheres fill 1/8 of the volume |
| Friction of a plate in turbulent flow, 0.00271 | `friction_of_a_plate_matches_reference` | NasaTurbulence2026 | 0.0027054, computed with the same model on fine meshes for the plate described there, Reynolds number 4.85 million |
| Curvature of a wafer | `thin_films_carry_loads` | formula of Stoney | formula |
| Electrical conductivity of copper, silver and gold | library of materials | Matula1979 | resistivities 1.678, 1.587 and 2.214e-8 Ωm at 293 K |
| Electrical conductivity of tungsten, molybdenum, tantalum and zinc | library of materials | Desai1984 | resistivities 5.28, 5.35, 13.15 and 5.964e-8 Ωm at 293 K |
| Electrical conductivity of pure aluminium | library of materials | DesaiJames1984 | resistivity 2.650e-8 Ωm at 293 K |
| Electrical conductivity of magnesium | library of materials | Chi1979 | resistivity 4.39e-8 Ωm at 293 K |
| Zinc, stiffness | library of materials | Ledbetter1977 | polycrystal: 101 GPa and 0.252 |
| Young's modulus of aluminium_pure, beryllium, cadmium, magnesium, molybdenum, niobium, palladium and tantalum; density of beryllium and niobium; electrical conductivity of iron, lead, nickel, palladium and tin | library of materials | Everhart1943 (NBS) | table 67, measured at room temperature. Taken only where newer handbooks agree within about 5 %, so the old moduli of titanium, zirconium, tin, lead, silver, gold, platinum and tungsten are left out |
| Thermal conductivity of copper, silver, gold, iron, silicon and tungsten | library of materials | Ho1972 | recommended values 401 and 429 W/(m K) at 300 K, 318 and 80.4 at 298 K, 148 at 300 K and 173 at 298 K |
| Thermal conductivity of the other pure metals and of germanium | library of materials | Ho1972 | recommended values at 298 K, zirconium at 300 K. Beryllium within 10 % |
| Density of pure metals, silicon and germanium | library of materials | Swanson1953 | from the lattice, measured with X-rays at 25 °C. Cast or sintered parts with pores are lighter |
| Heat capacity of pure metals and germanium, where marked | library of materials | Corruccini1960 (NBS) | tables, at 300 K |
| Thermal expansion of metals and germanium, where marked | library of materials | Corruccini1961 (NBS) | tables, slope at 293 K. The usual mean values between 20 and 100 °C or more are larger |
| Young's modulus and Poisson's ratio of iron, nickel and copper | library of materials | Ledbetter1973, Ledbetter1974 | recommended values for polycrystals: 205 GPa and 0.282; 197 GPa without a magnetic field and 0.296; 123.5 GPa and 0.350 |
| Heat capacity of iron, copper, tungsten and silicon | library of materials | WebBook2026 | 449.4, 385.1, 132.2 and 711.8 J/(kg K) at 298.15 K, from the equations of the NIST Chemistry WebBook that are based on the JANAF tables |
| Young's modulus and Poisson's ratio of polycrystalline silicon | library of materials | typical values | 160 GPa and 0.22 |
| Thermal expansion of silicon | library of materials | Swenson1983 | 2.555e-6 1/K at 293.15 K |
| Beryllium copper and phosphor bronze | library of materials | Simon1992 (NIST) | at 293 K. Bronze from the equations for the contents of tin and phosphorus, here 5 and 0.2 % |
| Constantan | library of materials | Watson1969 (NBS) | between the values at 0 and 50 °C: 21.8 and 23.3 W/(m K); 49.4e-8 Ωm |
| Nichrome | library of materials | Rosenberg1968 (NBS) | expansion between 20 and 100 °C; resistivity 112e-8 Ωm |
| Stiffness of oxide ceramics and the density where marked | library of materials | Munro2002 (NIST) | Young's and bulk modulus without pores at 0 °C; Poisson's ratio follows from both. Pores make them softer |
| Stiffness and density of carbides, borides and molybdenum disilicide | library of materials | Lang1960 (NBS) | mean of the samples, which contain some pores. Samples of zirconium diboride scatter: this is the densest group |
| Heat capacity of ceramics | library of materials | WebBook2026 | crystals at 298.15 K |
| Conductivity of oxide ceramics, diamond and special glasses | library of materials | Powell1966 | recommended values at 300 K. Oxides: 99.5 % pure and 98 % dense |
| Conductivity of graphite | library of materials | Ho1968 | grade ATJ at 300 K. Along the direction of pressing 98 W/(m K) |
| Permittivity of inorganic crystals | library of materials | Young1973 | static values, most near room temperature. Alumina: mean of 9.34, 9.34 and 11.54 along the axes of a crystal |
| Heat capacity of plastics | library of materials | Gaur1981, GaurWunderlich1981, Gaur1982, GaurLau1982, Gaur1983, GaurLau1983, GaurLauWunderlich1983, VarmaNair1991 | recommended values at 293 K, PEEK at 298 K. Polyethylene and polypropylene: mean of crystals and amorphous parts with the given fractions. Densities are those of samples |
| Expansion of pipes of ABS and PVC | library of materials | Tryon1975 (NBS) | 20 to 60 °C |
| Heat capacity of rubber and silica glass, expansion of other plastics and glasses | library of materials | Corruccini1960, Corruccini1961 (NBS) | tables at 293 K; acrylic between 70 and 77e-6 1/K |
| Gypsum board | library of materials | Kukuck2009 (NIST) | type X, dry heat capacity without the release of water |
| Stainless steel 304, aluminium 6061-T6, copper and Ti-6Al-4V, where marked | library of materials | Cryogenics2026 | the fits of NIST at 293 K: 304: 15.1 W/(m K), 470.5 J/(kg K), 199.5 GPa; 6061: 154 W/(m K), 70.4 GPa; copper: expansion of 16.6e-6; titanium: 7.37 W/(m K) |
| Other alloys and plastics, where marked | library of materials | Cryogenics2026 | the fits of NIST at 293 K, only where the data reach 290 K and the fit gives a plausible value. Left out: the heat capacity of polyimide, where the fit gives 747 J/(kg K), which seems too low |
| Water at 20 °C and 101325 Pa except its permittivity | library of materials | WebBook2026 | 998.21 kg/m³, 4184.1 J/(kg K), 1482.3 m/s; 1.0016e-3 Pa s; 0.598 W/(m K), as evaluated by the NIST Chemistry WebBook |
| Density, heat capacity and speed of sound of gases and liquids at 20 °C and 101325 Pa | library of materials | Arp1998, WebBook2026 | equations of state, as evaluated by the NIST Chemistry WebBook. Helium: tables between 280 and 300 K |
| Viscosity of gases and liquids at 20 °C and 101325 Pa | library of materials | Arp1998, WebBook2026, Friend1989 | as evaluated by the NIST Chemistry WebBook. Methane and helium: tables of the reports, within 10 % for helium |
| Conductivity of gases and liquids at 20 °C and 101325 Pa | library of materials | Arp1998, WebBook2026, Friend1989 | as evaluated by the NIST Chemistry WebBook. Helium: tables between 280 and 300 K |
| Air at 20 °C | library of materials | Stephan1985 | 0.0257 W/(m K) between 280 and 300 K at 1 bar. Density from the law of ideal gases; the other values are typical ones |
| Glass except its permittivity | library of materials | typical values | soda-lime silicate glass |
| Permittivity of water at 20 °C | library of materials | typical value | 80.2 |
| Curves of thermal conductivity | library of materials | Ho1972, Powell1966, WebBook2026, Stephan1985 | recommended values for metals and silicon; alumina 99.5 % pure and 98 % dense; water; air at 1 bar |
| Curves of electrical conductivity | library of materials | Matula1979, DesaiJames1984, Desai1984, Chi1979 | resistivities of copper, aluminium, zinc and magnesium from tables, of molybdenum from the polynomial above 250 K. Copper is corrected for its thermal expansion, aluminium and zinc are not |
| Curves of heat capacity | library of materials | WebBook2026 | equations of the NIST Chemistry WebBook evaluated at a few temperatures. Iron only up to 1000 K, below its peak at 1042 K |
| Stiffness and strength of hot steel | library of materials | Seif2016 (NIST) | equations for structural steel relative to 20 °C, evaluated between 20 and 900 °C. Without creep |
| Density of water and viscosities over the temperature | library of materials | WebBook2026 | water: NIST Chemistry WebBook at a few temperatures; air: usual equation for a dilute gas, 18.523e-6 Pa s at 300 K |
| Saturation of `magnetic_steel` | library of materials | Compumag2026 | the curve of TEAM problem 13 |
| All other values of the library | library of materials | typical values of handbooks | rounded, without an individual reference. Check them for anything that matters |
| Limits, tolerances and factors of the methods above | when to stop or to choose | - | checked by the tests of each method |
| Rule for triangles, 7 points, degree 5: weights 9/40, (155 ± √15)/1200, coordinates (6 ± √15)/21 | areas of curved facets | usual rule | exact for degree 5 and not for 6, computed for all monomials |
| Rule for tetrahedra, 5 points, degree 3: weights -4/5 and 9/20, coordinates 1/2 and 1/6 | volumes of curved cells | usual rule | exact for degree 3 and not for 4, computed for all monomials |
| Rules with 3 points for triangles and segments (Gauss) | areas and lengths | exact | follow from the exactness for degree 2 and 5 |
| 6√2, √2/12, √3/4, densities 2.3 and 8.5 | shape quality, numbers of cells | exact geometry of the regular simplex (4/√3 = 2.31, 6√2 = 8.49) | `cells_are_regular_in_their_own_metric` |
| 64 ε, error bound of the predicates | when exact arithmetic is needed | - | estimated by counting operations; `degenerate_and_nearly_degenerate_cases_are_exact` |
| Constants and shifts of the mixing function | pseudorandom numbers | usual constants of SplitMix | no result depends on their exact values |
| Golden angle π(3 - √5) | spread of points on a sphere | exact definition | not needed for accuracy |
| Foot 0.3048 m, yard 0.9144 m | units of drawings | exact definition | exact by definition |
| Inch 0.0254 m, 1e-6 and 1e-3 of it | units of drawings | exact definition | exact by definition |
| Codes of the units in DXF files | units of drawings | documentation of the vendor | - |
| Reference volumes and areas in the tests | tests | exact geometry | for instance 5π/12 for two balls and 16/3 r³ for two rods |
| Volume between two rods of different radii | `round_shapes` | integral of the exact cross sections, evaluated in the test | - |

## Bibliography

- **Arp1998**: V. D. Arp, R. D. McCarty, D. G. Friend, "Thermophysical properties of helium-4 from 0.8 to 1500 K with pressures to 2000 MPa", National Institute of Standards and Technology, Technical Note 1334 (revised, 1998), doi:10.6028/nist.tn.1334
- **Bugeat2022**: B. Bugeat, J.-C. Robinet, J.-C. Chassaing, P. Sagaut, "Low-frequency resolvent analysis of the laminar oblique shock wave/boundary layer interaction", J. Fluid Mech. 942 (2022) A43, doi:10.1017/jfm.2022.390
- **Chi1979**: T. C. Chi, "Electrical resistivity of alkaline earth elements", J. Phys. Chem. Ref. Data 8 (1979) 439-497, doi:10.1063/1.555599
- **Compumag2026**: International Compumag Society, "TEAM problems", descriptions of the problems 7, 13 and 30a with their results, https://www.compumag.org (read in December 2026)
- **Corruccini1960**: R. J. Corruccini, J. J. Gniewek, "Specific heats and enthalpies of technical solids at low temperatures", National Bureau of Standards, Monograph 21 (1960), doi:10.6028/nbs.mono.21
- **Corruccini1961**: R. J. Corruccini, J. J. Gniewek, "Thermal expansion of technical solids at low temperatures", National Bureau of Standards, Monograph 29 (1961), doi:10.6028/nbs.mono.29
- **Cryogenics2026**: National Institute of Standards and Technology, "Cryogenic material properties", https://trc.nist.gov/cryogenics (read in December 2026)
- **Desai1984**: P. D. Desai, T. K. Chu, H. M. James, C. Y. Ho, "Electrical resistivity of selected elements", J. Phys. Chem. Ref. Data 13 (1984) 1069-1096, doi:10.1063/1.555723
- **DesaiJames1984**: P. D. Desai, H. M. James, C. Y. Ho, "Electrical resistivity of aluminum and manganese", J. Phys. Chem. Ref. Data 13 (1984) 1131-1172, doi:10.1063/1.555725
- **Erturk2005**: E. Erturk, T. C. Corke, C. Gökçöl, "Numerical solutions of 2-D steady incompressible driven cavity flow at high Reynolds numbers", Int. J. Numer. Methods Fluids 48 (2005) 747-774, doi:10.1002/fld.953, arXiv:cs/0411047
- **Everhart1943**: J. L. Everhart, W. E. Lindlief, J. Kanegis, P. G. Weissler, F. Siegel, "Mechanical properties of metals and alloys", National Bureau of Standards, Circular 447 (1943), doi:10.6028/nbs.circ.447
- **Friend1989**: D. G. Friend, J. F. Ely, H. Ingham, "Tables for the thermophysical properties of methane", National Institute of Standards and Technology, Technical Note 1325 (1989), doi:10.6028/nist.tn.1325
- **Gaur1981**: U. Gaur, B. Wunderlich, "Heat capacity and other thermodynamic properties of linear macromolecules. II. Polyethylene", J. Phys. Chem. Ref. Data 10 (1981) 119-152, doi:10.1063/1.555636
- **Gaur1982**: U. Gaur, B. Wunderlich, "Heat capacity and other thermodynamic properties of linear macromolecules. V. Polystyrene", J. Phys. Chem. Ref. Data 11 (1982) 313-325, doi:10.1063/1.555663
- **Gaur1983**: U. Gaur, B. B. Wunderlich, B. Wunderlich, "Heat capacity and other thermodynamic properties of linear macromolecules. VII. Other carbon backbone polymers", J. Phys. Chem. Ref. Data 12 (1983) 29-63, doi:10.1063/1.555677
- **GaurLau1982**: U. Gaur, S.-F. Lau, B. B. Wunderlich, B. Wunderlich, "Heat capacity and other thermodynamic properties of linear macromolecules. VI. Acrylic polymers", J. Phys. Chem. Ref. Data 11 (1982) 1065-1089, doi:10.1063/1.555671
- **GaurLau1983**: U. Gaur, S.-F. Lau, B. B. Wunderlich, B. Wunderlich, "Heat capacity and other thermodynamic properties of linear macromolecules. VIII. Polyesters and polyamides", J. Phys. Chem. Ref. Data 12 (1983) 65-89, doi:10.1063/1.555678
- **GaurLauWunderlich1983**: U. Gaur, S.-F. Lau, B. Wunderlich, "Heat capacity and other thermodynamic properties of linear macromolecules. IX. Final group of aromatic and inorganic polymers", J. Phys. Chem. Ref. Data 12 (1983) 91-108, doi:10.1063/1.555679
- **GaurWunderlich1981**: U. Gaur, B. Wunderlich, "Heat capacity and other thermodynamic properties of linear macromolecules. IV. Polypropylene", J. Phys. Chem. Ref. Data 10 (1981) 1051-1064, doi:10.1063/1.555650
- **Hakkinen1959**: R. J. Hakkinen, I. Greber, L. Trilling, S. S. Abarbanel, "The interaction of an oblique shock wave with a laminar boundary layer", NASA Memo 2-18-59W (1959)
- **Ho1968**: C. Y. Ho, R. W. Powell, P. E. Liley, "Thermal conductivity of selected materials, part 2", National Bureau of Standards, NSRDS-NBS 16 (1968), doi:10.6028/nbs.nsrds.16
- **Ho1972**: C. Y. Ho, R. W. Powell, P. E. Liley, "Thermal conductivity of the elements", J. Phys. Chem. Ref. Data 1 (1972) 279-421, doi:10.1063/1.3253100
- **Hysing2009**: S. Hysing, S. Turek, D. Kuzmin, N. Parolini, E. Burman, S. Ganesan, L. Tobiska, "Quantitative benchmark computations of two-dimensional bubble dynamics", Int. J. Numer. Methods Fluids 60 (2009) 1259-1288, doi:10.1002/fld.1934, read as its report "Proposal for quantitative benchmark computations of bubble dynamics"
- **Kukuck2009**: S. Kukuck, "Heat and mass transfer through gypsum partitions subjected to fire exposures", National Institute of Standards and Technology, NISTIR 7461 (2009), doi:10.6028/nist.ir.7461
- **Kumar2025**: R. R. Kumar, S. Saini, N. R. Vadlamani, A. S. Chamarthi, "Assessment of gradient-based reconstruction and artificial diffusivity methods in simulating high-speed compressible flows", arXiv:2511.18042 (2025)
- **Lang1960**: S. M. Lang, "Properties of high-temperature ceramics and cermets", National Bureau of Standards, Monograph 6 (1960), doi:10.6028/nbs.mono.6
- **Ledbetter1973**: H. M. Ledbetter, R. P. Reed, "Elastic properties of metals and alloys, I. Iron, nickel, and iron-nickel alloys", J. Phys. Chem. Ref. Data 2 (1973) 531-618, doi:10.1063/1.3253127
- **Ledbetter1974**: H. M. Ledbetter, E. R. Naimon, "Elastic properties of metals and alloys. II. Copper", J. Phys. Chem. Ref. Data 3 (1974) 897-935, doi:10.1063/1.3253150
- **Ledbetter1977**: H. M. Ledbetter, "Elastic properties of zinc: A compilation and a review", J. Phys. Chem. Ref. Data 6 (1977) 1181-1203, doi:10.1063/1.555564
- **Lui2022**: H. F. S. Lui, T. R. Ricciardi, W. R. Wolf, J. Braun, I. Rahbari, G. Paniagua, "Unsteadiness of shock-boundary layer interactions in a Mach 2.0 supersonic turbine cascade", Phys. Rev. Fluids 7 (2022) 094602, doi:10.1103/PhysRevFluids.7.094602, arXiv:2204.08065
- **Marquis2019**: S. G. Marquis, V. Sulzer, R. Timms, C. P. Please, S. J. Chapman, "An asymptotic derivation of a single particle model with electrolyte", J. Electrochem. Soc. 166 (2019) A3693-A3706, doi:10.1149/2.0341915jes, arXiv:1905.12553
- **Marquis2020**: S. G. Marquis, R. Timms, V. Sulzer, C. P. Please, S. J. Chapman, "A suite of reduced-order models of a single-layer lithium-ion pouch cell", J. Electrochem. Soc. 167 (2020) 140513, doi:10.1149/1945-7111/abbce4, arXiv:2008.03691
- **Matula1979**: R. A. Matula, "Electrical resistivity of copper, gold, palladium, and silver", J. Phys. Chem. Ref. Data 8 (1979) 1147-1298, doi:10.1063/1.555614
- **Munro2002**: R. G. Munro, "Elastic moduli data for polycrystalline oxide ceramics", National Institute of Standards and Technology, NISTIR 6853 (2002), doi:10.6028/nist.ir.6853
- **NasaTurbulence2026**: NASA Langley Research Center, "Turbulence modeling resource", https://tmbwg.github.io/turbmodels (read in December 2026)
- **Powell1966**: R. W. Powell, C. Y. Ho, P. E. Liley, "Thermal conductivity of selected materials", National Bureau of Standards, NSRDS-NBS 8 (1966), doi:10.6028/nbs.nsrds.8
- **Rosenberg1968**: S. J. Rosenberg, "Nickel and its alloys", National Bureau of Standards, Monograph 106 (1968), doi:10.6028/nbs.mono.106
- **Savarino2026**: F. Savarino, D. Sipp, G. Rigas, "Optimal non-linear mechanisms for laminar-turbulent transition of a shock-induced separated shear layer", arXiv:2605.09559 (2026)
- **Seif2016**: M. Seif, J. Main, J. Weigand, F. Sadek, L. Choe, C. Zhang, J. Gross, W. Luecke, D. McColskey, "Temperature-dependent material modeling for structural steels: Formulation and application", National Institute of Standards and Technology, Technical Note 1907 (2016), doi:10.6028/NIST.TN.1907
- **Simon1992**: N. J. Simon, E. S. Drexler, R. P. Reed, "Properties of copper and copper alloys at cryogenic temperatures", National Institute of Standards and Technology, Monograph 177 (1992), doi:10.6028/nist.mono.177
- **Stephan1985**: K. Stephan, A. Laesecke, "The thermal conductivity of fluid air", J. Phys. Chem. Ref. Data 14 (1985) 227-234, doi:10.1063/1.555749
- **Swanson1953**: H. E. Swanson et al., "Standard X-ray diffraction powder patterns", National Bureau of Standards, Circular 539, volumes 1 to 5 (1953-1955), doi:10.6028/nbs.circ.539v1
- **Swenson1983**: C. A. Swenson, "Recommended values for the thermal expansivity of silicon from 0 to 1000 K", J. Phys. Chem. Ref. Data 12 (1983) 179-182, doi:10.1063/1.555681
- **Tryon1975**: M. Tryon, "Thermal properties of selected plastic piping used in housing", National Bureau of Standards, NBSIR 74-629 (1975), doi:10.6028/nbs.ir.74-629
- **Turek2006**: S. Turek, J. Hron, "Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow", in Fluid-Structure Interaction, Springer (2006) 371-385, doi:10.1007/3-540-34596-5_15
- **Turek2010**: S. Turek, J. Hron, M. Razzaq, H. Wobker, M. Schäfer, "Numerical benchmarking of fluid-structure interaction: a comparison of different discretization and solution approaches", in Fluid Structure Interaction II, Springer (2010) 413-424, doi:10.1007/978-3-642-14206-2_15
- **VarmaNair1991**: M. Varma-Nair, B. Wunderlich, "Heat capacity and other thermodynamic properties of linear macromolecules X. Update of the ATHAS 1980 data bank", J. Phys. Chem. Ref. Data 20 (1991) 349-404, doi:10.1063/1.555882
- **VilaPerez2021**: J. Vila-Pérez, M. Giacomini, R. Sevilla, A. Huerta, "Hybridisable discontinuous Galerkin formulation of compressible flows", Arch. Comput. Methods Eng. 28 (2021) 753-784, doi:10.1007/s11831-020-09508-z, arXiv:2009.06396
- **Watson1969**: T. W. Watson, D. R. Flynn, "Thermal conductivity, electrical resistivity, and thermoelectric power of a specimen of constantan", National Bureau of Standards, Report 10126 (1969), doi:10.6028/nbs.rpt.10126
- **WebBook2026**: P. J. Linstrom, W. G. Mallard (editors), "NIST Chemistry WebBook", National Institute of Standards and Technology, Standard Reference Database 69, https://webbook.nist.gov (read in December 2026)
- **Young1973**: K. F. Young, H. P. R. Frederikse, "Compilation of the static dielectric constant of inorganic solids", J. Phys. Chem. Ref. Data 2 (1973) 313-410, doi:10.1063/1.3253121
