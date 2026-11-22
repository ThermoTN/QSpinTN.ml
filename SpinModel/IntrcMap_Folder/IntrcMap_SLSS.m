function [Intr, edges, dimers] = IntrcMap_SLSS(Para)
% Each square edge carries J Si.Sj and each orthogonal dimer carries JD Si.Sj.
Lx = Para.Geo.Lx;
Ly = Para.Geo.Ly;
wrapX = strcmp(Para.Geo.BCX, 'PBC');
wrapY = strcmp(Para.Geo.BCY, 'PBC');
if (wrapX && mod(Lx,2)) || (wrapY && mod(Ly,2))
    error('QSpinTN:SLSS:Period', 'Each periodic SS direction must have even length.');
end

site = @(x,y) (x-1)*Ly + y;
edges = zeros(0,2);
dimers = zeros(0,2);
for x = 1:Lx
    nextX = mod(x,Lx) + 1;
    hasX = x < Lx || wrapX;
    for y = 1:Ly
        nextY = mod(y,Ly) + 1;
        hasY = y < Ly || wrapY;
        if hasX
            edges(end+1,:) = [site(x,y), site(nextX,y)];
        end
        if hasY
            edges(end+1,:) = [site(x,y), site(x,nextY)];
        end
        % Anchor each occupied plaquette at (x,y), including across seams.
        if hasX && hasY
            if mod(x,2) == 1 && mod(y,2) == 1
                dimers(end+1,:) = [site(x,y), site(nextX,nextY)];
            elseif mod(x,2) == 0 && mod(y,2) == 0
                dimers(end+1,:) = [site(x,nextY), site(nextX,y)];
            end
        end
    end
end
edges = sort(edges,2);
dimers = sort(dimers,2);
couplings = [repmat(Para.Model.J, size(edges,1), 1); ...
             repmat(Para.Model.JD, size(dimers,1), 1)];
Intr = DiagonalExchangeMap(Para.d, [edges; dimers], repmat(couplings,1,3));
end
