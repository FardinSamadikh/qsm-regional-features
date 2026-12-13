function run_synthetic_decompose(toolbox, output, mode)
% Fit a generated three-pool phantom with the external DECOMPOSE-QSM solver.
% Call from the repository root with the adapter on the MATLAB search path.
arguments
    toolbox (1,:) char
    output (1,:) char
    mode (1,:) char {mustBeMember(mode, {'fit','inputs'})} = 'fit'
end
assert(~isfolder(output) && ~isfile(output), 'Choose a new output directory.');
mkdir(output);
te = 0.004:0.004:0.032;
b0 = 3;
gamma = 2*pi*42.57748;              % rad/s per ppm per tesla
k = (2/3)*gamma*b0;                 % localized phase rate per ppm
a = 323.5;                          % susceptibility-dependent decay rate, s^-1/ppm
[x,y,z] = ndgrid(linspace(0,1,7),linspace(0,1,5),[0,1]);
fp = 0.1 + 0.45*x;
fd = 0.1 + 0.30*y;
f0 = 1-fp-fd;
cp = 0.065 + 0.005*z;               % positive-pool input, ppm
cd = -0.055 - 0.005*z;              % negative-pool input, ppm
r0 = 12 + 2*y;                      % reference decay, s^-1
signal = zeros([size(x),numel(te)]);
for e=1:numel(te)
    t=te(e);
    signal(:,:,:,e) = fp.*exp(-(r0+a*abs(cp)+1i*k*cp)*t) ...
                    + fd.*exp(-(r0+a*abs(cd)+1i*k*cd)*t) ...
                    + f0.*exp(-r0*t);
end
magnitude = abs(signal);
qsm_ppm = -unwrap(angle(signal),[],4)./(k*reshape(te,1,1,1,[]));
support = true(size(x));
TE_seconds = te; B0_T = b0; affine = eye(4);
input_mat = fullfile(output,'synthetic-inputs.mat');
save(input_mat,'magnitude','qsm_ppm','support','TE_seconds','B0_T','affine','-v7');
if strcmp(mode,'inputs')
    return
end
fit_dir = fullfile(output,'fit');
decompose_qsm_v066(toolbox,fit_dir,'native',input_mat);
fit = load(fullfile(fit_dir,'native_group_1_native.mat'),'PCS','DCS','composite');
PCS=fit.PCS; DCS=fit.DCS; composite=fit.composite;
save(fullfile(output,'synthetic-fit.mat'),'PCS','DCS','composite','magnitude','qsm_ppm','te','b0','-v7');
end
