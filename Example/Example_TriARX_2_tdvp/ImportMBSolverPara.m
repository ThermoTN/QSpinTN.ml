function [ Para ] = ImportMBSolverPara( Para )
% function [ Para ] = ImportMBSolverPara( Para )
switch Para.ManyBodySolver
    case {'ED', 'ED_C'}
        % // beta list for ED
        beta_list = 0.0025.*2.^(0:1:15).*2^0.1;
        for int = 0.3:0.2:0.9
            beta_list = [beta_list, 0.0025.*2.^(0:1:15).*2^int];
        end
        beta_list = sort(beta_list);
        Para.beta_list = beta_list;
        
    case 'iLTRG'
        % // Trotter step
        Para.tau = 0.01;
        
        % Percentage change of field when calculate susceptibility
        % Recommended value
        %       Zero field     0.25
        %       Finite field   0.01
        Para.DeltaHRatio = 0.25;
        % // N_max: iLTRG iterations
        Para.N_max = floor(Para.beta_max / 2 / Para.tau) + 3;
        
        % // Trotter order
        Para.TroOrd = '1';      % '1' only
        % // D_max: bond dimension of rho(beta/2)
        Para.D_max = 80;
        
        % // Number of interp
        Para.InterNum = 80;
        
    case 'XTRG'
        
        % // SETTEN initial tau
        Para.tau0 = 0.00025;   
        
        % It: XTRG iterations
        Para.It = 20;
        
        % //D: bond dimension of rho(beta)
        % D_list = [Di for i steps, Dj for j steps, etc .]
        % Recommended value 200
        % Bigger is more accurate
        Para.D_list = 1:1:Para.It;
        Para.D_list(:) = 100;
        Para.D_list(end:-1:end-4) = 100;
        
        Para.sweep_step = 3;
        % //MCrit: bond dimension compressing H^n
        % used in SETTN initialization of rho(tau)
        % Recommended value 200
        % Bigger is more accurate
        Para.MCrit = 100;
        
        % //XTRG runtime parameters
        Para.Ver = 'Memory';
        % max iterations of MPO varitional product
        Para.VariProd_step_max = 10000;
        % max iterations of MPO varitional sum
        Para.VariSum_step_max = 10000;
        % max expensian order of SETTN
        Para.SETTN_init_step_max = 10000;
    
    case 'tanTRG'

        % // SETTEN initial tau
        Para.tau0 = 2^-15;
        Para.TSRGStol = 1e-12;
        Para.beta_max = 100;
        [Para.tau_step, Para.beta_c ] = GetStepFunc(Para.tau0, [1, 0.25], 16);
        Para.Full2 = false;
        Para.beta_switch = 2;
        Para.TanTRGUpdateSites = "cbe"; % RSVD-CBE by default (1: one-site, 2: two-site, "auto": Full2/beta_switch)
        Para.TanTRGEnvStorage = 'memory'; % 'disk' offloads sweep environments
        Para.TanTRGEnvRoot = '/tmp/ygao'; % Set the appropriate scratch root on a server
        Para.TanTRGKeepEnv = true; % false removes this run's environment directory
        Para.CBERatio = 0.1; % RSVD expansion target: (1+ratio)*MCrit
        Para.CBEOversampling = 8;
        Para.CBEPowerIterations = 1;
        Para.CBESvdTol = 1e-12; % Expansion singular-value cutoff; DMRG SVD cutoff
        Para.CBEExpansionCap = []; % Optional temporary bond cap, >= MCrit
        % //D: bond dimension of rho(beta)
        % D_list = [Di for i steps, Dj for j steps, etc .]
        % Recommended value 200
        % Bigger is more accurate
        
        % //MCrit: bond dimension compressing H^n
        % used in SETTN initialization of rho(tau)
        % Recommended value 200
        % Bigger is more accurate
        Para.MCrit = 200;
        
        % //XTRG runtime parameters
        Para.Ver = 'Memory';
        % max iterations of MPO varitional product
        Para.VariProd_step_max = 10000;
        % max iterations of MPO varitional sum
        Para.VariSum_step_max = 10000;
        % max expensian order of SETTN
        Para.SETTN_init_step_max = 4;
        
    case 'DMRG'
        Para.MCrit = 100;
        Para.saveMPS = true;
        % //DMRG runtime parameters
        Para.Ver = 'Memory';
        % max iterations of MPO varitional product
        Para.VariProd_step_max = 10000;
        % max iterations of MPO varitional sum
        Para.VariSum_step_max = 10000;
        % max expensian order of SETTN
        Para.SETTN_init_step_max = 10000;
        
        Para.DK = 32;
        Para.tol = 1e-14;
        Para.DMRGStepMax = 100; % Maximum sweeps per stage
        Para.DMRGSweepTol = 1e-8; % Relative energy AND change of maximum bond entropy
        Para.DMRGUpdateSites = "auto"; % "auto": two-site -> one-site on energy rise; or 1 / 2 / "cbe" (RSVD)
        Para.CBERatio = 0.1; % RSVD expansion target: (1+ratio)*MCrit
        Para.CBEOversampling = 8;
        Para.CBEPowerIterations = 1;
        Para.CBESvdTol = 1e-12; % Expansion singular-value cutoff; DMRG SVD cutoff
        Para.CBEExpansionCap = []; % Optional temporary bond cap, >= MCrit
        Para.DMRGEnvStorage = 'memory'; % 'memory' or 'disk', for both stages
        Para.DMRGEnvRoot = fullfile(tempdir, 'qspintn_dmrg'); % Disk cache parent
        Para.DMRGKeepEnv = true; % Retain disk environments; false cleans them on return
        Para.DMRGInitialMPSFile = ''; % Previous MAT filename (Rslt.T or T); empty starts fresh
end

end

function [ tau_step, beta_c ] = GetStepFunc(tau, cric, beta_list)
Step = floor(log(cric(1)/tau)/log(2));
beta_c = tau * 2.^(2:Step);
tau_step = tau * 2.^(1:Step-1)/4;
beta_c = beta_c * 0.999;
beta_c = [beta_c, cric(1), beta_list(1:end)];
tau_step = [tau_step, (cric(1)-tau*2.^Step)/4, cric(2:end)];
end
