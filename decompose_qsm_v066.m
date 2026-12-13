function decompose_qsm_v066(toolbox, destination, mode, input_mat)
% Run an independent DECOMPOSE-QSM v0.6.6 sample benchmark or native fit.
% Native MAT fields: magnitude, qsm_ppm, support, TE_seconds, B0_T, affine.
arguments
    toolbox (1,:) char
    destination (1,:) char
    mode (1,:) char {mustBeMember(mode, {'sample','native','check'})}
    input_mat (1,:) char = ''
end
if ~strcmp(mode,'check')
    assert(isfile(fullfile(toolbox,'decompose_qsm_arr_v06.p')) || ...
           isfile(fullfile(toolbox,'decompose_qsm_arr_v06.m')), 'Missing external v0.6.6 solver.');
    addpath(toolbox,'-begin');
    assert(~isfolder(destination) && ~isfile(destination), 'Choose an unused output directory.');
end
if strcmp(mode,'sample')
    mag = double(niftiread(fullfile(toolbox,'sample_data','test_mag.nii')));
    qsm = double(niftiread(fullfile(toolbox,'sample_data','test_QSM.nii')));
    acquisition = load(fullfile(toolbox,'sample_data','acq_param.mat'),'TE','B0');
    assert(ndims(mag)==3 && isequal(size(mag),size(qsm)), 'Sample expects X by Y by echo.');
    n = size(mag,3);
    te = double(acquisition.TE(:)');
    b0 = double(acquisition.B0);
    assert(numel(te)==n && all(isfinite(te)) && all(diff(te)>0) && te(1)>0);
    assert(isscalar(b0) && isfinite(b0) && b0>0);
    idx = find(all(isfinite(mag) & mag>0 & isfinite(qsm),3));
    assert(numel(idx)>=256, 'Sample has too few usable voxels.');
    pick = idx(round(linspace(1,numel(idx),256)));
    mag = reshape(mag,[],n);
    qsm = reshape(qsm,[],n);
    mag = reshape(mag(pick,:),16,16,n);
    qsm = reshape(qsm(pick,:),16,16,n);
    groups = [1,5,30]; scale = 1; iterations = 10;
    % The upstream sample is passed in its supplied units with automatic scaling.
else
    in = load(input_mat,'magnitude','qsm_ppm','support','TE_seconds','B0_T','affine');
    mag = double(in.magnitude); qsm = double(in.qsm_ppm);
    assert(ndims(mag)==4 && isequal(size(mag),size(qsm)), 'Expected matching 4D arrays.');
    assert(all(isfinite(in.support(:))) && all(ismember(in.support(:),[0,1])));
    roi = logical(in.support);
    assert(any(roi(:)) && isequal(size(roi),size(mag(:,:,:,1))), 'Invalid support.');
    te = double(in.TE_seconds(:)'); b0 = double(in.B0_T);
    assert(numel(te)==size(mag,4) && numel(te)>=3 && all(isfinite(te)) && ...
        te(1)>0 && all(diff(te)>0) && te(end)<1, 'Provide ascending echo times in seconds.');
    assert(isscalar(b0) && isfinite(b0) && b0>0, 'B0 must be specified in tesla.');
    affine = in.affine;
    assert(isequal(size(affine),[4,4]) && all(isfinite(affine(:))) && ...
        abs(det(affine(1:3,1:3)))>eps, 'Invalid NIfTI voxel-to-world affine.');
    for e=1:numel(te)
        m=mag(:,:,:,e); q=qsm(:,:,:,e);
        assert(all(m(roi)>0 & isfinite(m(roi))) && all(isfinite(q(roi))), 'Invalid echo in support.');
        m(~roi)=0; q(~roi)=0;
        mag(:,:,:,e)=m; qsm(:,:,:,e)=q;
        for p=1:e-1
            previous_m=mag(:,:,:,p); previous_q=qsm(:,:,:,p);
            assert(~isequal(m(roi),previous_m(roi)) && ~isequal(q(roi),previous_q(roi)), ...
                'Repeated echo map. Supply true echo-specific QSM and magnitude.');
        end
    end
    if strcmp(mode,'check')
        fprintf('Checked %d echo pairs and %d supported voxels.\n', numel(te), nnz(roi));
        return
    end
    groups = 1; scale = 0; iterations = 50;
end
mkdir(destination);
metrics = struct([]);
for k=1:numel(groups)
    group = groups(k);
    prefix = fullfile(destination,sprintf('%s_group_%d',mode,group));
    started = tic;
    % Use the documented serial execution option. No pool or scheduler needed.
    [PCS,DCS,composite] = decompose_qsm_arr_v06(mag,qsm,te,b0,prefix,0,group,scale,iterations,323.5);
    elapsed = toc(started);
    expected = size(mag); expected = expected(1:end-1);
    assert(isequal(size(PCS),expected) && isequal(size(DCS),expected) && isequal(size(composite),expected));
    assert(all(isfinite(PCS(:))) && all(isfinite(DCS(:))) && all(isfinite(composite(:))));
    if k==1, first_p = double(PCS); first_d = double(DCS); end
    metrics(k).voxels_per_group = group;
    metrics(k).runtime_s = elapsed;
    metrics(k).PCS_rmse_vs_group1 = sqrt(mean((double(PCS(:))-first_p(:)).^2));
    metrics(k).DCS_rmse_vs_group1 = sqrt(mean((double(DCS(:))-first_d(:)).^2));
    if strcmp(mode,'native')
        PCS(~roi)=0; DCS(~roi)=0; composite(~roi)=0;
        save([prefix '_native.mat'],'PCS','DCS','composite','te','b0','affine','roi','-v7.3');
    end
end
save(fullfile(destination,'completed.mat'),'metrics','scale','iterations','groups','mode');
end
