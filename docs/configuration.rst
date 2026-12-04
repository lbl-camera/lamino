Configuration Reference
=======================

Complete reference for TOML (or JSON, same keys) configuration files used by Tomocam-lamino

Configuration File Structure
-----------------------------

The configuration file uses TOML format with three main sections:

* ``[[input]]`` - Input data specifications, repeat for each orientation
* ``[output]`` - Output file settings
* ``[recon_params]`` - Reconstruction parameters

Input Section
-------------

Each ``[[input]]`` block specifies one dataset:

.. code-block:: toml

   [[input]]
   filename = "/path/to/projections.tiff"
   angles = "/path/to/angles.txt"
   gamma = 45 

Parameters
~~~~~~~~~~

**filename** (string, required)
   Path to TIFF stack containing projection images.

**angles** (string, required)
   Path to text file with projection angles (one per line).
   Angles can be in degrees or radians.

**gamma** (number, required)
   Orientation angle in degrees for this dataset.

**beta** (number, optional, default 0)
   Tilt of the rotation axis in degrees.

**shifts** (string, optional)
   Text file with one ``dx dy`` pair (pixels) per projection: per-projection
   center-of-rotation shifts. Takes priority over ``cor-offset``.

**cor-offset** (array of 2 numbers, optional)
   ``[dx, dy]`` center-of-rotation shift in pixels, applied to every projection.

**alignment** (string, optional)
   TOML file written by ``alignlsq`` that overrides this dataset's angles,
   ``gamma``, ``beta`` and shifts. Keys read: ``corrected_angles_deg`` (required),
   ``gamma_deg``, ``beta_deg`` and ``shifts_px`` (one ``[dx, dy]`` per projection).

.. note::
   **Angle convention.** The projection rotation is
   ``R = Rx(angle) * Ry(beta) * Rz(gamma)``, where ``Rx``, ``Ry`` and ``Rz`` are all
   active, counter-clockwise (right-handed) positive rotations. This is the same
   convention as ``alignlsq``, so the ``corrected_angles_deg``, ``beta_deg`` and
   ``gamma_deg`` it writes can be used here without any sign change. ``gamma`` is
   only defined relative to the other datasets in the same reconstruction. The
   convention is checked by ``tests/test_rotation_convention.cpp``.

Multiple Inputs
~~~~~~~~~~~~~~~

For vector reconstruction, specify multiple input blocks:

.. code-block:: toml

   [[input]]
   filename = "gamma0_stack.tiff"
   angles = "gamma0_angles.txt"
   gamma = 0

   [[input]]
   filename = "gamma45_stack.tiff"
   angles = "gamma45_angles.txt"
   gamma = 45

   [[input]]
   filename = "gamma90_stack.tiff"
   angles = "gamma90_angles.txt"
   gamma = 90

Output Section
--------------

Specifies output file settings:

.. code-block:: toml

   [output]
   filename = "reconstruction.tiff"
   formats = ["tiff", "vti"]

Parameters
~~~~~~~~~~

**filename** (string, default ``./recon.tiff``)
   Output file name. For ``"tiff"`` a trailing ``.tif``/``.tiff`` is dropped and the
   three magnetization components are written as ``<name>0.tiff``,
   ``<name>1.tiff`` and ``<name>2.tiff``. The ``"vti"`` file is written to
   ``filename`` as given.

**formats** (array of strings, optional)
   List of output formats to generate. Default: ``["tiff", "vti"]``

   Available formats:

   * ``"tiff"`` - one 32-bit float TIFF stack per component
   * ``"vti"`` - VTK ImageData format (all components) for ParaView/VisIt

Reconstruction Parameters
-------------------------

Main reconstruction settings:

.. code-block:: toml

   [recon_params]
   max_iters = 100
   tol = 1e-5
   xtol = 1e-5
   recon_dims = [21, 511, 511]

Parameters
~~~~~~~~~~

**max_iters** (integer, default 100)
   Maximum number of iterations (CG iterations for unregularized
   reconstruction, outer iterations for the regularized solvers).
   Typical values: 20-100 for regularized solvers; unregularized CG on
   ill-conditioned data should be stopped early (about 100-150).

**tol** (float, default 1e-5)
   Convergence tolerance for objective function.
   Reconstruction stops when relative change < tol.
   Typical values: 1e-5 to 1e-3.

**xtol** (float, default 1e-5)
   Convergence tolerance for solution update.
   Reconstruction stops when relative change in x < xtol.
   Typical values: 1e-5 to 1e-3.

**warm_start_iters** (integer, optional)
   Number of conjugate-gradient iterations used to initialise the
   constant-magnitude solvers (``const_mag``, or ``combined`` with
   ``const_mag = true``). The constraint ``|m| = M0`` makes the ADMM non-convex.
   Started from the raw backprojection, a large ``rho`` pins it to a poor first
   projection and the unconstrained voxels outside the support absorb the data.
   Starting from a data-fit CG solution avoids this. Default: 50. Set 0 to
   start from the backprojection instead (the behaviour before this option
   existed). Ignored by the other regularizers.

**recon_double** (bool, optional)
   Run the whole GPU reconstruction (projections, NUFFTs, FFTs and the solver)
   in double precision. Default: false (single precision). Single-precision CG
   on ill-conditioned problems (e.g. thin volumes with a wide detector)
   stagnates and then diverges after a few hundred iterations because rounding
   noise in the operator is amplified by its smallest eigenvalues; double
   precision converges monotonically. It needs about twice the device memory.

**recon_dims** (array of 3 integers, required)
   Reconstruction volume dimensions ``[thickness, height, width]``.
   Tomocam-lamino will truncate even dimensions by 1.
   
   * First dimension (small compared to x- and y-axis): Sample thickness (z-axis)
   * Second dimension: Height (y-axis)
   * Third dimension: Width (x-axis)

**mask** (string, optional)
   TIFF file with a binary support (values > 0.5 are inside) on which the
   constant-magnitude constraint ``|m| = M0`` is enforced by the ``const_mag``
   and ``combined`` regularizers. The file is a 3D array
   ``[thickness, height, width]`` of ``mask_dims``; a single 2D image
   (``[1, height, width]``) is applied to every thickness slice. Voxels outside
   the mask (and the internal padding) are unconstrained. By default every voxel
   of ``recon_dims`` is constrained. Use ``scripts/make_mask.py`` to create a
   mask from a scalar reconstruction.

**mask_dims** (array of 3 integers, optional)
   Size ``[thickness, height, width]`` of the mask. The mask is centred in
   ``recon_dims`` along all three axes and each entry must not exceed the
   corresponding ``recon_dims`` entry. Without a ``mask`` file it defines a
   centred window of ones, so the constraint is also limited along z. Default:
   ``recon_dims``.

Regularization
--------------

With no ``[recon_params.regularizer]`` section the reconstruction is plain
conjugate gradient (CG) on the normal equations, stopped by ``max_iters``,
``tol`` and ``xtol``. Otherwise ``method`` selects one of ``"split_bregman"``,
``"const_mag"`` or ``"combined"``.

.. note::
   **Amplitude.** The projections are used as given; they are not normalised by
   their maximum. A projection is taken to be the line integral of
   :math:`\mathbf{d}\cdot\mathbf{m}` along the beam in voxel units, as
   :math:`-\log(I/I_0)` data are (see ``projection_scale`` in
   ``include/padding.h``); the ``forward`` program writes data in the same
   convention. Data written by ``forward`` therefore reconstruct to the
   amplitude of the magnetisation that produced them; for measured data the
   reconstruction is the magnetic contrast per voxel (contrast times voxel
   size). The amplitude does not depend on the padding, the polar grid or the
   reconstruction thickness (``recon_dims[0]``). ``Ms`` is in these units, and
   the TV weights act on data of their actual range.

   Before this convention, the solvers multiplied the data by the padded
   thickness :math:`N_1` = ``padded_dim(recon_dims[0], 1.4142)`` (e.g. 11 for
   9 slices, 21 for 15), and ``forward`` divided its output by the padded
   thickness of the simulated box. To reuse old settings, divide ``Ms`` and
   ``lambda`` / ``lambda_tv`` by :math:`N_1` (``rho`` and ``mu`` are
   unchanged); multiply data from the old ``forward`` by the padded thickness
   of its box.

Split Bregman Method
~~~~~~~~~~~~~~~~~~~~

Efficient total variation regularization:

.. code-block:: toml

   [recon_params.regularizer]
   method = "split_bregman"

   [recon_params.regularizer.split_bregman]
   inner_iters = 3
   lambda = 1.0
   mu = 10.0

Parameters:

**lambda** (float)
   Regularization strength. Higher values = more smoothing.
   Range: 0.001 - 10.0. Typical: 0.01 - 0.5.

**mu** (float)
   Penalty parameter for split Bregman algorithm.
   Range: 1.0 - 100.0. Typical: 5.0 - 20.0.

**inner_iters** (int, default 1)
   Split-Bregman runs a CG for data-fidelity part

Constant Magnitude
~~~~~~~~~~~~~~~~~~

Constant-magnitude constraint :math:`|m| = M_0` without TV:

.. code-block:: toml

   [recon_params.regularizer]
   method = "const_mag"

   [recon_params.regularizer.const_mag]
   mu = 10.0
   inner_iters = 5
   zero_outside = false

Only ``mu``, ``inner_iters`` and ``zero_outside`` are read here. The ``rho``,
``rho_growth``, ``rho_max``, ``estimate_Ms`` and ``Ms`` options exist only for
``method = "combined"`` (use ``const_mag = true`` and ``lambda_tv = 0`` there to
get the constant-magnitude constraint with them). The non-convex solver is
initialised from ``warm_start_iters`` CG iterations.

Combined Constant Magnitude / TV
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A constant-magnitude constraint (:math:`|m| = M_0`, with unknown :math:`M_0`)
combined with total variation, solved with one ADMM solver. Each term can be
switched on or off independently; at least one must be active.

.. code-block:: toml

   [recon_params.regularizer]
   method = "combined"

   [recon_params.regularizer.combined]
   const_mag = true
   lambda_tv = 0.1
   mu = 10.0
   inner_iters = 5

Parameters:

**const_mag** (bool)
   Enforce uniform magnitude inside the reconstructed region. Default: true.

**lambda_tv** (float)
   TV weight; 0 disables TV. Default: 0.

**mu**, **inner_iters**
   As for split Bregman (defaults 10 and 1). ``mu`` is the TV penalty.

**rho** (float)
   Penalty of the magnitude split :math:`z = m`. 0 (default) means
   :math:`\rho = \mu`.

**rho_growth** (float), **rho_max** (float)
   Continuation: after each outer iteration
   :math:`\rho \leftarrow \min(\rho \cdot \text{rho\_growth}, \text{rho\_max})`
   and the multiplier is rescaled so that :math:`\rho b_z` is unchanged.
   ``rho_growth`` must be >= 1 (rho never decreases); ``rho_max = 0`` means
   unbounded. Default: no continuation.

**estimate_Ms** (bool), **Ms** (float)
   By default :math:`M_s` is re-estimated every iteration as the mean of
   :math:`|m + b_z|` over the region. Set ``estimate_Ms = false`` and ``Ms > 0``
   to hold it fixed. ``Ms`` is in the units of the magnetisation (e.g. 1 for
   normalised micromagnetic data simulated with ``forward``).

**zero_outside** (bool)
   Set :math:`z = 0` outside the reconstructed region instead of leaving the
   padding free. Default: false.

.. note::

   The sphere constraint is nonconvex, so the solver converges to a stationary
   point that depends on the initialization. Suggested workflow (starting
   points are heuristics, not established results):

   1. Run TV without ``const_mag`` to get a baseline.
   2. Run with ``const_mag = true`` and ``rho_growth`` about 1.01 - 1.05 up to
      ``rho_max`` about 10 - 50 times ``rho``; start ``rho`` at the order of
      ``mu``.

Complete Example
----------------

Full configuration file example:

.. code-block:: toml

   # Tomocam-lamino Reconstruction Configuration

   # Input datasets - multiple for vector reconstruction
   [[input]]
   filename = "/data/mcd/gamma0_projections.tiff"
   angles = "/data/mcd/gamma0_angles.txt"
   gamma = 0

   [[input]]
   filename = "/data/mcd/gamma45_projections.tiff"
   angles = "/data/mcd/gamma45_angles.txt"
   gamma = 45

   [[input]]
   filename = "/data/mcd/gamma90_projections.tiff"
   angles = "/data/mcd/gamma90_angles.txt"
   gamma = 90

   # Output configuration
   [output]
   filename = "mcd_vector_recon.tiff"
   formats = ["tiff", "vti"]

   # Reconstruction parameters
   [recon_params]
   max_iters = 100
   tol = 1e-5
   xtol = 1e-5
   recon_dims = [21, 511, 511]

   # Regularization - Split Bregman
   [recon_params.regularizer]
   method = "split_bregman"

   [recon_params.regularizer.split_bregman]
   lambda = 1.0
   mu = 10.0
   inner_iters = 3

Parameter Selection Guide
--------------------------

Choosing Reconstruction Dimensions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Consider:

* **Memory**: Larger dimensions need more RAM (~4 bytes per voxel)
* **Resolution**: Match your detector pixel size
* **Coverage**: Ensure all sample features are captured

Typical values:

* Small samples:  11 x 255 x 255
* Large samples: 21 x 511 x 511

Choosing Regularization Parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**For Split Bregman:**

1. Start with ``lambda = 1.0``, ``mu = 10.0``
2. Increase lambda if reconstruction is noisy
3. Decrease lambda if reconstruction is over-smoothed
4. Adjust mu if convergence is slow (increase) or unstable (decrease)

Convergence Parameters
~~~~~~~~~~~~~~~~~~~~~~

* Set ``max_iters`` high enough (50-100) for convergence
* Use ``tol`` and ``xtol`` around 1e-5 for good quality
* Monitor convergence in output logs
* Reduce tolerances if reconstruction quality is insufficient

Best Practices
--------------

1. **Start Simple**: Begin with default parameters
2. **Iterate**: Adjust one parameter at a time
3. **Validate**: Check reconstruction quality visually
4. **Document**: Keep notes on successful parameter combinations
5. **Batch**: Use same settings for similar samples

Troubleshooting
---------------

**Reconstruction too noisy**
   Increase regularization (lambda)

**Reconstruction too smooth/blurry**
   Decrease regularization

**Slow convergence**
   * Increase max_iters
   * Adjust mu (split Bregman)
   * Check input data quality

**Out of memory**
   Reduce recon_dims

**Poor reconstruction quality**
   * Verify input data and angles
   * Adjust regularization method
   * Ensure sufficient angular coverage
