% Open square with directed exchange J Si.Sj + Dij.(Si x Sj).
here = fileparts(mfilename('fullpath'));
repo = fileparts(fileparts(here));
addpath(here, fullfile(repo,'ManyBodySolver','TensorFunction'));

geo = struct('Lx',2, 'Ly',2, 'L',4, 'BCX','OBC', 'BCY','OBC');
Para = struct('Geo',geo, 'L',geo.L, 'd',2, 'IntrcMap_Name','IntrcMap_SquareDM');
% Site IDs are (x-1)*Ly+y. Traverse the plaquette clockwise.
Para.Model.bonds = [1 2; 2 4; 4 3; 3 1];
Para.Model.J = 0.5;
% Each row is [Dx Dy Dz] on the corresponding directed bond above.
Para.Model.D = [0.2 0 0.1; 0 0.3 0.1; -0.2 0 0.1; 0 -0.3 0.1];

Hmpo = AutomataInit(Para);
Hdense = MPO2H(Hmpo.A);
fprintf('Square with DM: ground-state energy %.8f\n', min(eig(Hdense)));
