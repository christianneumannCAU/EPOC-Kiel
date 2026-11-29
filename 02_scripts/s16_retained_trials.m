clc; clear all; close all;

%% prepare everything

% path to folder with ICA weights
path                = "C:\Users\chris\Desktop\EPOC\EPOC-Kiel\01_data\01_individual_data_after_ICA";

% list of all .mat files
data = dir(fullfile(path, '*.mat'));

MAIN                = 'C:\Users\chris\Desktop\EPOC\EPOC-Kiel\';                       % paste path to EPOC folder
cd(MAIN);                                                                   % go into EPOC folder

epocPath            = genpath(MAIN);
fieldtripPath       = genpath('C:\Users\chris\Desktop\EPOC\EPOC-Kiel\04_software\fieldtrip-20250106');
epocPath            = strrep(epocPath, fieldtripPath, '');                  % add fieldtrip seperately from the rest 

addpath(epocPath);                                                          % add EPOC 
addpath('C:\Users\chris\Desktop\EPOC\EPOC-Kiel\04_software\fieldtrip-20250106');      % and fieldtrip 

PATHIN      = [MAIN '01_data\00_bids\'];
PATHOUT     = [MAIN '01_data\'];


% prepare patients 
patient             = dir(PATHIN);
patient([1,2],:)    = [];

isVP                = startsWith({patient.name}, "sub");
patient             = patient(isVP);

% prepare layout
cfg = [];
load('BC-128-pass-lay.mat');
cfg.elec            = elec;
layout              = ft_prepare_layout(cfg);

%% Loop over every participant

for i               = 1:length(data)
    %% read raw data 

    datapath        = fullfile(path, data(i).name);
    load(datapath);
    sub             = data(i).name(1:end-4);

    %% delete bad channels
    idx             = find(strcmp({patient.name}, sub));                    % find the Index in patient
    cfg             = [];
    cfg.channel     = setdiff(data_r.label, bad_channels_all{idx});         % remove noisy channels
    data_c          = ft_selectdata(cfg, data_r);

    %% apply filters

    cfg = [];
    cfg.demean      = 'yes';                                                % remove DC offset
    cfg.hpfilter    = 'yes';
    cfg.hpfreq      = 1;                                                    % high-pass filter, cutting everything under 1 Hz
    cfg.hpfilttype  = 'firws';
    cfg.lpfilter    = 'yes';
    cfg.lpfreq      = 90;                                                   % low-pass filter, cutting everything over 90 Hz 
    cfg.lpfilttype  = 'firws';
    cfg.bsfilter    = 'yes'; 
    cfg.bsfreq      = [49 51];                                              % remove 50 Hz frequencies from outlet
    cfg.bsfilttype  = 'firws';
    cfg.pad         = 'nextpow2';
    data_p          = ft_preprocessing(cfg, data_c);

    %% segment data

    % search for pvt data
    cd([PATHIN sub filesep 'eeg']);
    indat                   = dir(fullfile(PATHIN, patient(idx).name, 'eeg', '*pvt_eeg.vhdr'));   

    % search for events
    cfg                     = [];
    cfg.dataset             = [PATHIN sub filesep 'eeg' filesep indat.name];
    events                  = ft_read_event(cfg.dataset);

    % prepare ft_definetrial
    cfg.trialdef.eventtype  = 'Markers';
    cfg.trialdef.eventvalue = 'Trial start';
    cfg.trialdef.prestim    = 1.2;
    cfg.trialdef.poststim   = 1.2;
    
    try
        cfg                 = ft_definetrial(cfg); 
    catch ME
        % skip loop 
        warning('Skipping subject %d due to error: %s', i, ME.message);
        continue; 
    end

    %% Remove practice trials and invalid reaction times

    % Get trial start and button press markers
    values = string({events.value});

    start_samples = [events(values == "Trial start").sample]';
    bp_samples    = [events(values == "BP").sample]';

    % Match EEG trials to their original stimulus markers
    trl_onsets = cfg.trl{:,1} - cfg.trl{:,3};
    nTrials = size(cfg.trl, 1);

    marker_idx = zeros(nTrials, 1);

    for t = 1:nTrials
        matches = find(abs(start_samples - trl_onsets(t)) <= 1);

        assert(numel(matches) == 1, ...
            'No unique marker match for trial %d in %s', t, sub);

        marker_idx(t) = matches;
    end

    % Check that each marker is used only once
    assert(numel(unique(marker_idx)) == nTrials, ...
        'Duplicate marker assignment for %s', sub);

    % Calculate reaction times
    rt = NaN(nTrials, 1);

    for t = 1:nTrials

        m = marker_idx(t);

        % Find next stimulus marker
        if m < numel(start_samples)
            next_start = start_samples(m+1);
        else
            next_start = Inf;
        end

        % Find first button press after stimulus
        bp = bp_samples(bp_samples > start_samples(m) & ...
                        bp_samples < next_start);

        if ~isempty(bp)
            rt(t) = (bp(1) - start_samples(m)) / data_p.fsample;
        end
    end

    % Identify valid trials using ORIGINAL trial numbers
    valid_trials = marker_idx > 8 & ...
                   rt >= 0.1 & rt <= 1.0;

    % Display trial counts
    fprintf('%s:\n', sub);
    fprintf('  Stimulus markers: %d\n', numel(start_samples));
    fprintf('  EEG trials before exclusion: %d\n', nTrials);
    fprintf('  Practice trials excluded: %d\n', sum(marker_idx <= 8));
    fprintf('  RT < 100 ms: %d\n', sum(rt(marker_idx > 8) < 0.1));
    fprintf('  RT > 1000 ms: %d\n', sum(rt(marker_idx > 8) > 1.0));
    fprintf('  Missing button presses: %d\n', sum(isnan(rt(marker_idx > 8))));
    fprintf('  Remaining trials: %d\n', sum(valid_trials));

    % Remove excluded trials
    cfg.trl = cfg.trl(valid_trials, :);

    % Segment remaining trials
    data_t = ft_redefinetrial(cfg, data_p);

    %% delete bad components
    
    cfg             = [];
    cfg.component   = rejected_comps(:)'; 
    comp.label      = arrayfun(@(x) sprintf('IC%d', x), 1:size(comp.unmixing,1), 'UniformOutput', false);

    data_ti         = ft_rejectcomponent(cfg,comp, data_t); 

    %% remove eog

    cfg             = [];
    cfg.channel     = 'all';
    cfg.channel     = ft_channelselection({'all', '-31', '-32'}, data_ti.label);
    data_ti         = ft_selectdata(cfg, data_ti);

    %% remove bad epochs

    orig_labels             = data_ti.label;
    
    % convert to eeglab
    EEG                     = fieldtrip2eeglab(data_ti);
    
    % detect and delete artefacts with jointprob
    % Check for NaNs oder Infs
    if any(isnan(EEG.data(:))) || any(isinf(EEG.data(:)))
        warning('data contains NaNs or Infs – pop_jointprob skipped.');
        continue;
    else
        [EEG, bad_epochs]   = pop_jointprob(EEG, 1, 1:EEG.nbchan, 3, 3, 0, 1, 0);
    end

    
    % convert back to fieldtrip
    data_tc                 = eeglab2fieldtrip(EEG, 'preprocessing');
    data_tc.label           = orig_labels;

    % How many trials per participant? 
    all_bad_trials{i}       = sum(EEG.reject.rejjp);
    all_retained_trials{i} = numel(EEG.reject.rejjp) - sum(EEG.reject.rejjp);
end

retained = cell2mat(all_retained_trials);

fprintf('Retained Trials: Median = %.1f, Range = %d–%d\n', ...
    median(retained), min(retained), max(retained));