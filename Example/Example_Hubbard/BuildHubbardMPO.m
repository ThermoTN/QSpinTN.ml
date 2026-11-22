function [Hmpo, Intr] = BuildHubbardMPO(L, bonds, t, U)
% Spinful Hubbard Hamiltonian with one four-state Fock space per lattice site.
% Each row [i j] contributes -t c_i' c_j + h.c. for both spins.
% BuildHubbardMPO() gives a four-site open chain with t=1 and U=4.
arguments
    L (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(L,2)} = 4
    bonds (:,2) double {mustBeInteger,mustBePositive} = [(1:L-1).' (2:L).']
    t (1,1) double = 1
    U (1,1) double {mustBeReal} = 4
end
if any(bonds(:) > L) || any(bonds(:,1) == bonds(:,2))
    error('QSpinTN:Hubbard:Bond', 'Each hopping bond must join two distinct sites in 1..L.');
end
repo = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(repo,'ManyBodySolver','TensorFunction'));

% Basis: empty, up, down, up-down. The up orbital precedes down on each site.
up = zeros(4);   up(1,2) = 1;   up(3,4) = 1;
down = zeros(4); down(1,3) = 1; down(2,4) = -1;
annihilators = {up, down};
parity = diag([1,-1,-1,1]);
doubleOccupancy = diag([0,0,0,1]);

Intr = struct('site',{}, 'operator',{}, 'J',{});
if U ~= 0
    for i = 1:L
        Intr(end+1) = struct('site',i, 'operator',{{doubleOccupancy}}, 'J',U);
    end
end
if t ~= 0
    for b = 1:size(bonds,1)
        pair = sort(bonds(b,:));
        sites = pair(1):pair(2);
        hop = t;
        if bonds(b,1) ~= pair(1)
            hop = conj(t);
        end
        interior = repmat({parity},1,numel(sites)-2);
        for spin = 1:2
            f = annihilators{spin};
            forward = [{f' * parity}, interior, {f}];
            backward = [{parity * f}, interior, {f'}];
            Intr(end+1) = struct('site',sites, 'operator',{forward},  'J',-hop);
            Intr(end+1) = struct('site',sites, 'operator',{backward}, 'J',-conj(hop));
        end
    end
end
Hmpo = AutomataInit_MPO(Intr,struct('d',4),L);
end
