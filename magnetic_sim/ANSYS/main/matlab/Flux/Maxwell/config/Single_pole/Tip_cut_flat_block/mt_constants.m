function c = mt_constants()
%MT_CONSTANTS  Single_pole / Tip_cut_flat_block: flat plate pole, tip cut flat at half width 0.236 mm (Maxwell solver).
%   Geometry measured with OCP (OpenCASCADE) from
%     D:\Maxwell_sim\Single_pole\cad\Tip_cut_flat_block.STEP
%   whose steel solid is identical to the CAD source of truth
%     CAD_model/difference_pole/STEP/Tip_cut_flat_block.STEP   (steel volume 3492.75 mm^3, mm)
%   Build: D:\Maxwell_sim\Single_pole\scripts\build.py -> project\Tip_cut_flat_block.aedt
%   Field: export\Tip_cut_flat_block\B.fld (export.py)
%
%   SINGLE pole (one pole, one coil, one excitation):
%     - frame of the STEP: pole front at x = 0, pole axis = +x (tip -> base), no rotation
%     - one excitation -> N_I = 1, apdl_to_paper_idx = 1 (identity, new model)
%   Every value below is measured from this case's own STEP or read from build.py / export.py;
%   nothing is copied from another model's config.

    % ===== (1) Routing =====
    c.strategy          = 'single_pole';             % translate to origin only (no rotation)
    c.apdl_to_paper_idx = 1;                         % one coil = P1
    c.default_variant   = 'maxwell';
    c.regions           = {'all'};
    c.R_load            = [];                        % no pre-filter ball; .fld box is already local
    c.N_I               = 1;                         % one excitation
    c.pole_shape        = 'cut_plate';                % plate family (iron mask in sp_load.m handles plate wedges only)

    c.fld_dir           = 'D:\Maxwell_sim\Single_pole\export\Tip_cut_flat_block';
    c.fld_files         = {'B.fld'};
    %   Header: Min [-1.55 -1.55 -3.1] mm, Max [1.55 1.55 0] mm, step 0.02 mm (Maxwell global frame)
    %   -> 156 x 156 x 156 nodes; z = -1.5 mm lies on a grid plane, x = 0 and y = 0 do NOT
    %   (x, y grid = -1.55 + 0.02k). Points inside the steel are exported too (filter with the iron mask).
    c.fld_files_variant.maxwell = c.fld_files;
    c.fld_variant_subdir = false;
    c.v_method          = 'grid';                    % regular .fld grid -> trilinear

    % ===== (2) Geometry (CAD measured, Maxwell global frame, [m]) =====
    % --- pole: flat plate (z = -3 .. 0 mm); the flat-plate pole cut at x = 1 mm and moved -1 mm ---
    c.PLATE_Z       = [-3e-3, 0];                    % plate z range
    c.PLATE_T       = 3e-3;                          % thickness
    c.PLATE_ZMID    = -1.5e-3;                       % mid-plane
    c.POLE_TIP_R    = 0;                             % no tip fillet: flat cut face at x = 0
    c.CUT_FACE_HALF_W = 0.236e-3;                    % cut face y = +-0.236 mm, z -3 .. 0 mm
    c.TIP_HALF_ANG  = 11.4918;                       % [deg] wedge half angle (face normal (-0.199237, +-0.979951, 0))
    c.TIP_WEDGE_XMAX = 13.826e-3;                    % wedge ends here (half width 3.047 mm); iron mask valid up to this x
    c.PLATE_HALF_W  = 3.047e-3;                      % straight part y = +-3.047 mm, x 13.826 .. 36.086 mm
    c.PLATE_X       = [0, 36.09175e-3];              % plate x range (last 5.75 um, x 36.086 .. 36.09175, joins the block)

    % --- block (steel, one solid with the pole and core; planar faces) ---
    c.BLOCK_X       = [36.09175e-3, 57.09175e-3];   % front face (pole joins here) .. back face
    c.BLOCK_BAR_W   = 10e-3;                         % central bar y = +-5 mm, full length
    c.BLOCK_BAR_Z1  = [-4e-3, 4e-3];                 % bar z range for x 36.09175 .. 41.09175 mm
    c.BLOCK_BAR_Z2  = [-4e-3, 6e-3];                 % bar z range for x 41.09175 .. 57.09175 mm (core sits on z = 6)
    c.BLOCK_BAR_X1  = 41.09175e-3;                    % x where the bar top steps from z = 4 to z = 6 mm
    c.BLOCK_WING_Y  = [5e-3, 10e-3];                 % side wings |y| = 5 .. 10 mm
    c.BLOCK_WING_Z  = [-4e-3, 1e-3];                 % wing z range
    c.BLOCK_WING_X  = [36.09175e-3, 44.09175e-3];   % wing x range

    % --- core (steel, part of the same solid) ---
    c.CORE_XY       = [46.09175e-3; 0];              % core axis = coil axis
    c.CORE_R        = 5e-3;
    c.CORE_Z        = [6e-3, 13e-3];

    % --- coil (built in AEDT by build.py, not in the STEP) ---
    %   coil = Cyl(R 8, H 7) - Cyl(R 5.05), z 6 .. 13 mm, on the core axis (50 um clearance to the R 5 core)
    %   Winding1: 1 A stranded; Coil1 = 70 conductors, 'Point out of terminal' = true,
    %   terminal coil_Section1 = section on the y = 0 plane, half on the pole side (x < core axis)
    c.COIL_R        = [5.05e-3, 8e-3];
    c.COIL_Z        = [6e-3, 13e-3];
    c.I_coil        = 1;                             % [A] Maxwell winding current

    % --- materials and mesh (build.py) ---
    c.mu_r_steel    = 280;                           % "Linear steel 1018" (project material, linear)
    c.SPHERE1_C     = [0; 0; -1.5e-3];                 % Sphere1 (air) centre
    c.SPHERE1_R     = 1.55e-3;                        % Sphere1 radius (minus the steel inside: pole_tip, pole)
    c.TIP_LEN       = 1e-3;                          % pole_tip = first 1 mm of the pole (x 0 .. 1 mm), own body
    c.MESH_H        = 0.04e-3;                       % length-based mesh in pole_tip and Sphere1 (pole, coil 4 mm)

    % ===== (3) Calibration frame =====
    %   origin = centre of the cut face at mid-height of the plate (Sphere1 centre); pole axis = +x (tip -> base).
    c.pole_tip      = [0; 0; -1.5e-3];                     % tip point in the Maxwell global frame
    c.WP            = c.pole_tip;                    % origin in the Maxwell global frame
    c.SPH_OFST      = 0;                             % no rotation; translation is done with c.WP
    c.pole_axis     = [1; 0; 0];                     % unit vector tip -> base
    c.pole_tip_wp   = [0; 0; 0];
    c.R_act         = eye(3);
    c.Pc_base       = [1; 0; 0];                     % charge direction for the single excitation
    c.pole_labels   = {'P1'};

    % Calibration region: not decided yet (fill in before running main)
    c.calib.center     = [0; 0; 0];                  % ball centre in the tip frame
    c.calib.R          = [];                         % ball radius [m]  (TODO)
    c.calib.sampling   = '';                         % sampling scheme   (TODO)

    % ===== (4) Sign convention + physical constants =====
    c.s_source = +1;                                 % B.fld raw is source: b_x < 0 in the air just ahead of the tip
    c.N_c      = 70;                                 % turns (Coil1 conductor number)
    c.mu_0     = 4*pi*1e-7;
    c.k_m      = 1e-7;
end
