function [ Lattice, ModelConf ] = SpinModel_KitaevHei( )
% Honeycomb Kitaev-Heisenberg model on x-, y- and z-type bonds.
% A gamma bond carries J Si.Sj + Kgamma Si^gamma Sj^gamma.

% =============================================================
% DEFAULT SETTINGS
% =============================================================
ModelConf.ModelName = 'KitaevHei';
ModelConf.ModelName_Full = 'Kitaev Heisenberg Model';
ModelConf.IntrcMap = 'IntrcMap_KitaevHei';
ModelConf.AvlbSolver = {'ED', 'XTRG', 'DMRG', 'tTRG'};    % can be solved by ED (high-T) and XTRG (low-T)
ModelConf.LocalSpin = '1/2';
ModelConf.Symm = 'C';
% Parameters' name in Hamiltonian
ModelConf.Para_Name = {'J'; 'Kx'; 'Ky'; 'Kz'};
% Parameters' unit
%  'K':   Set the unit as Kelvin.
%  'ES':  Set the unit as energy scale, i.e. the correspoding term
%         interaction strength is [*] times of energy scale.
ModelConf.Para_Unit = {'K'; 'K'; 'K'; 'K'};
% Energy scale of this model, choose one from ModelConf.Para_Name
ModelConf.Para_EnScale = 'J';
ModelConf.Para_EnScaleWhenZero = 1;  % kelvin, for the J = 0 limit

ModelConf.gFactor_Num = 3;
% Choose the type of Lande g factor
%  'xyz': The direction of g factor is given along Sx, Sy, or Sz as [1,0,0], [0,1,0], [0,0,1] respectively.
%  'dir': The direction of g factor is given along a chosen direction as [x, y, z] where x^2+y^+z^2 = 1;
%         under this setting, the CmDatagInfo and ChiDatagInfo is required
%         when importing the data to decide use which g factor for conversion.
ModelConf.gFactor_Type = 'xyz';
ModelConf.gFactor_Name = cell(ModelConf.gFactor_Num, 1);
ModelConf.gFactor_Vec = cell(ModelConf.gFactor_Num, 1);
ModelConf.gFactor_Range = cell(ModelConf.gFactor_Num, 1);
ModelConf.gFactor_Name{1} = 'gx';
ModelConf.gFactor_Vec{1} = [1,0,0];
ModelConf.gFactor_Name{2} = 'gy';
ModelConf.gFactor_Vec{2} = [0,1,0];
ModelConf.gFactor_Name{3} = 'gz';
ModelConf.gFactor_Vec{3} = [0,0,1];

% =============================================================
% LATTICE GEOMETRY SETTINGS
% =============================================================
Lattice.Lx = 3;
Lattice.Ly = 4;
Lattice.BCX = 'OBC';   % OBC only.
Lattice.BCY = 'OBC';
Lattice.L = Lattice.Lx * Lattice.Ly;

% =============================================================
% PARAMETERS OPTIMIZATION RANGE SETTINGS
% =============================================================
% Independent exchange ranges in kelvin
ModelConf.Para_Range = repmat({[-2, 2]}, 4, 1);
% gx range
ModelConf.gFactor_Range{1} = [4, 4.6];
% gy range
ModelConf.gFactor_Range{2} = [4, 4.6];
% gz range
ModelConf.gFactor_Range{3} = [4.6, 5];
end

