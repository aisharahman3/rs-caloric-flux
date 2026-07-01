# caloric-flux

Steady-state heat transfer, the three classic modes plus a small
resistance-network helper for composite walls.

* `conduction` — Fourier's law for a plane slab, and its thermal resistance.
* `convection` — Newton's law of cooling, and film resistance.
* `radiation` — Stefan-Boltzmann net exchange, plus a linearised coefficient
  so you can fold radiation into an overall `h`.
* `SeriesWall` — stack conductive layers and convective films in series and
  read off the total resistance / heat rate.

Everything is steady state and one-dimensional. No transient terms, no
finite-element meshing — just the algebra you'd do on paper, made repeatable.

## Quick look

```rust
use caloric_flux::{conduction, SeriesWall};

// 4 mm glass pane, 1 m², 20 K across it.
let q = conduction::slab(1.4, 1.0, 0.004, 293.0, 273.0);

// Insulated wall: inside film + brick + outside film.
let wall = SeriesWall::new()
    .with_film(8.0, 10.0)
    .with_layer(0.72, 10.0, 0.11)
    .with_film(20.0, 10.0);
let through = wall.heat_rate(22.0);
```

## Units

SI. Radiation temperatures must be absolute (kelvin); conduction and convection
only care about the difference.

## License

BSD-3-Clause. See `LICENSE`.
