%% Create a TSE sequence and export for execution
% Modified version for optical detuning trigger timing.
%
% Requirement implemented here:
%   1) Trigger and its RF pulse are in the SAME Pulseq block.
%   2) Trigger starts exactly 8 ms before the RF waveform starts.
%   3) Trigger ends exactly when the RF waveform ends.
%   4) Trigger is NOT split across blocks.
%
% To make this possible for every refocusing pulse while retaining
% a valid spin-echo timing, the spacer tSp is set to 15 ms and TE1/ESP is
% recalculated accordingly. The pre-refocusing gradient block and the RF
% plateau are merged into one extended z-gradient block.

%% Instantiation and gradient limits
system = mr.opts('MaxGrad', 30, 'GradUnit', 'mT/m', ...
    'MaxSlew', 170, 'SlewUnit', 'T/m/s', 'rfRingdownTime', 100e-6, ...
    'rfDeadTime', 100e-6, 'adcDeadTime', 10e-6);

seq = mr.Sequence(system);

%% Sequence parameters
fov = 256e-3;
Nx = 256; Ny = 256; necho = 4; Nslices = 1;
rflip = 150;
if (numel(rflip)==1), rflip = rflip + zeros([1 necho]); end
sliceThickness = 5e-3;

TR = 2000e-3;
TEeff = 75e-3; % desired effective TE; actual value is quantized by ESP

samplingTime = 6.4e-3;
readoutTime = samplingTime + 2*system.adcDeadTime;

tEx = 2.5e-3;
tExwd = tEx + system.rfRingdownTime + system.rfDeadTime;

tRef = 2e-3;
tRefwd = tRef + system.rfRingdownTime + system.rfDeadTime;

% Optical-switch trigger requirement
trigAdvance = 8e-3; % trigger starts 8 ms before RF waveform starts

% Make the pre/post-readout spacer long enough that a complete, unsplit
% trigger can live in the same block as each refocusing RF pulse.
tSp = 15e-3;

% For this TSE implementation, ESP = TE1 = tRefwd + readoutTime + 2*tSp.
TE1 = 2*tSp + readoutTime + tRefwd;

tSpex = 0.5*(TE1 - tExwd - tRefwd);

fspR = 1.0;
fspS = 0.5;
dG = 250e-6; % standard ramp time

rfex_phase = pi/2;
rfref_phase = 0;

fprintf('\n--- Requested optical-trigger timing ---\n');
fprintf('Trigger advance before RF waveform = %.3f ms\n', 1e3*trigAdvance);
fprintf('Calculated tSp                   = %.3f ms\n', 1e3*tSp);
fprintf('Calculated TE1 / ESP             = %.3f ms\n', 1e3*TE1);
fprintf('Calculated tSpex                 = %.3f ms\n', 1e3*tSpex);

%% Base gradients and RF pulses
%%% Slice selection
flipex = 90*pi/180;
[rfex, gz] = mr.makeSincPulse(flipex, system, 'Duration', tEx, ...
    'SliceThickness', sliceThickness, 'apodization', 0.5, ...
    'timeBwProduct', 4, 'PhaseOffset', rfex_phase, 'use', 'excitation');

% Delay RF excitation so that its trigger can precede the RF waveform by 8 ms.
% rfDeadTime is kept before the actual waveform.
rfex.delay = trigAdvance + system.rfDeadTime;

GSex = mr.makeTrapezoid('z', system, 'amplitude', gz.amplitude, ...
    'FlatTime', tExwd, 'riseTime', dG);

flipref = rflip(1)*pi/180;
[rfref, gz2] = mr.makeSincPulse(flipref, system, 'Duration', tRef, ...
    'SliceThickness', sliceThickness, 'apodization', 0.5, ...
    'timeBwProduct', 4, 'PhaseOffset', rfref_phase, 'use', 'refocusing');

GSref = mr.makeTrapezoid('z', system, 'amplitude', GSex.amplitude, ...
    'FlatTime', tRefwd, 'riseTime', dG);

AGSex = GSex.area/2;
GSspr = mr.makeTrapezoid('z', system, 'area', AGSex*(1+fspS), ...
    'duration', tSp, 'riseTime', dG);
GSspex = mr.makeTrapezoid('z', system, 'area', AGSex*fspS, ...
    'duration', tSpex, 'riseTime', dG);

%% Digital trigger for the 90-deg excitation
% RF waveform starts at rfex.delay and lasts tEx.
% Trigger starts exactly 8 ms before it and ends exactly at RF waveform end.
trig_Ex = mr.makeDigitalOutputPulse('ext1', ...
    'delay', rfex.delay - trigAdvance, ...
    'duration', trigAdvance + tEx, ...
    'system', system);

%% Readout gradient
deltak = 1/fov;
kWidth = Nx*deltak;

GRacq = mr.makeTrapezoid('x', system, 'FlatArea', kWidth, ...
    'FlatTime', readoutTime, 'riseTime', dG);
adc = mr.makeAdc(Nx, 'Duration', samplingTime, ...
    'Delay', system.adcDeadTime);

GRspr = mr.makeTrapezoid('x', system, 'area', GRacq.area*fspR, ...
    'duration', tSp, 'riseTime', dG);
GRspex = mr.makeTrapezoid('x', system, 'area', GRacq.area*(1+fspR), ...
    'duration', tSpex, 'riseTime', dG);

AGRspr = GRspr.area;
AGRpreph = GRacq.area/2 + AGRspr;
GRpreph = mr.makeTrapezoid('x', system, 'Area', AGRpreph, ...
    'duration', tSpex, 'riseTime', dG);

%% Phase encoding
nex = floor(Ny/necho);
pe_steps = (1:(necho*nex)) - 0.5*necho*nex - 1;
if 0 == mod(necho,2)
    pe_steps = circshift(pe_steps, [0,-round(nex/2)]);
end

[~,iPEmin] = min(abs(pe_steps));
k0curr = floor((iPEmin-1)/nex) + 1;
k0prescr = max(round(TEeff/TE1),1);
PEorder = circshift(reshape(pe_steps,[nex,necho])', k0prescr-k0curr);
phaseAreas = PEorder*deltak;

fprintf('Prescribed center echo index      = %d\n', k0prescr);
fprintf('Expected effective TE             = %.3f ms\n', 1e3*k0prescr*TE1);

%% Split/recombine gradients into blocks
%%% Excitation block: combine original GS1 + GS2
GS12times = [0, ...
             GSex.riseTime, ...
             GSex.riseTime + GSex.flatTime];
GS12amp = [0, ...
           GSex.amplitude, ...
           GSex.amplitude];
GS12 = mr.makeExtendedTrapezoid('z', ...
    'times', GS12times, 'amplitudes', GS12amp);

% Align the end of GS12 with the end of the RF ringdown window.
GS12.delay = trigAdvance + tExwd - GS12.shape_dur;

%%% GS3: excitation rephasing/spoiling, ending at GSref amplitude
GS3times = [0, ...
            GSspex.riseTime, ...
            GSspex.riseTime + GSspex.flatTime, ...
            GSspex.riseTime + GSspex.flatTime + GSspex.fallTime];
GS3amp = [GSex.amplitude, ...
          GSspex.amplitude, ...
          GSspex.amplitude, ...
          GSref.amplitude];
GS3 = mr.makeExtendedTrapezoid('z', ...
    'times', GS3times, 'amplitudes', GS3amp);

%%% GS4: refocusing slice-selection plateau
GS4times = [0, GSref.flatTime];
GS4amp = [GSref.amplitude, GSref.amplitude];
GS4 = mr.makeExtendedTrapezoid('z', ...
    'times', GS4times, 'amplitudes', GS4amp);

%%% GS5: refocusing crusher -> zero
GS5times = [0, ...
            GSspr.riseTime, ...
            GSspr.riseTime + GSspr.flatTime, ...
            GSspr.riseTime + GSspr.flatTime + GSspr.fallTime];
GS5amp = [GSref.amplitude, ...
          GSspr.amplitude, ...
          GSspr.amplitude, ...
          0];
GS5 = mr.makeExtendedTrapezoid('z', ...
    'times', GS5times, 'amplitudes', GS5amp);

%%% GS7: zero -> crusher -> GSref amplitude
GS7times = [0, ...
            GSspr.riseTime, ...
            GSspr.riseTime + GSspr.flatTime, ...
            GSspr.riseTime + GSspr.flatTime + GSspr.fallTime];
GS7amp = [0, ...
          GSspr.amplitude, ...
          GSspr.amplitude, ...
          GSref.amplitude];
GS7 = mr.makeExtendedTrapezoid('z', ...
    'times', GS7times, 'amplitudes', GS7amp);

%%% NEW: merge GS3 + GS4 for the FIRST ref pulse
% This lets the complete trigger and the first rfref live in one block.
GS34times = [0, ...
             GSspex.riseTime, ...
             GSspex.riseTime + GSspex.flatTime, ...
             tSpex, ...
             tSpex + tRefwd];
GS34amp = [GSex.amplitude, ...
           GSspex.amplitude, ...
           GSspex.amplitude, ...
           GSref.amplitude, ...
           GSref.amplitude];
GS34 = mr.makeExtendedTrapezoid('z', ...
    'times', GS34times, 'amplitudes', GS34amp);

%%% NEW: merge GS7 + GS4 for every SUBSEQUENT ref pulse
% tSp = 15 ms, so the trigger can start within this block and remain unsplit.
GS74times = [0, ...
             GSspr.riseTime, ...
             GSspr.riseTime + GSspr.flatTime, ...
             tSp, ...
             tSp + tRefwd];
GS74amp = [0, ...
           GSspr.amplitude, ...
           GSspr.amplitude, ...
           GSref.amplitude, ...
           GSref.amplitude];
GS74 = mr.makeExtendedTrapezoid('z', ...
    'times', GS74times, 'amplitudes', GS74amp);

%%% Readout gradients
GR3 = GRpreph;

GR5times = [0, ...
            GRspr.riseTime, ...
            GRspr.riseTime + GRspr.flatTime, ...
            GRspr.riseTime + GRspr.flatTime + GRspr.fallTime];
GR5amp = [0, ...
          GRspr.amplitude, ...
          GRspr.amplitude, ...
          GRacq.amplitude];
GR5 = mr.makeExtendedTrapezoid('x', ...
    'times', GR5times, 'amplitudes', GR5amp);

GR6times = [0, readoutTime];
GR6amp = [GRacq.amplitude, GRacq.amplitude];
GR6 = mr.makeExtendedTrapezoid('x', ...
    'times', GR6times, 'amplitudes', GR6amp);

GR7times = [0, ...
            GRspr.riseTime, ...
            GRspr.riseTime + GRspr.flatTime, ...
            GRspr.riseTime + GRspr.flatTime + GRspr.fallTime];
GR7amp = [GRacq.amplitude, ...
          GRspr.amplitude, ...
          GRspr.amplitude, ...
          0];
GR7 = mr.makeExtendedTrapezoid('x', ...
    'times', GR7times, 'amplitudes', GR7amp);

%% RF/trigger timing inside the merged refocusing blocks
% These are base templates; frequency/phase offsets are copied per slice below.
rfref_first = rfref;
rfref_first.delay = tSpex + system.rfDeadTime;
trig_RefFirst = mr.makeDigitalOutputPulse('ext1', ...
    'delay', rfref_first.delay - trigAdvance, ...
    'duration', trigAdvance + tRef, ...
    'system', system);

rfref_next = rfref;
rfref_next.delay = tSp + system.rfDeadTime;
trig_RefNext = mr.makeDigitalOutputPulse('ext1', ...
    'delay', rfref_next.delay - trigAdvance, ...
    'duration', trigAdvance + tRef, ...
    'system', system);

fprintf('\n--- Refocusing trigger check (relative to merged block) ---\n');
fprintf('First ref trigger start           = %.3f ms\n', 1e3*trig_RefFirst.delay);
fprintf('First ref RF waveform start       = %.3f ms\n', 1e3*rfref_first.delay);
fprintf('Subsequent ref trigger start      = %.3f ms\n', 1e3*trig_RefNext.delay);
fprintf('Subsequent ref RF waveform start  = %.3f ms\n', 1e3*rfref_next.delay);
fprintf('Ref trigger duration              = %.3f ms\n', 1e3*(trigAdvance+tRef));

%% TR fill time
% The merged blocks do NOT change the physical timing relative to the
% equivalent GS3+GS4 and GS7+GS4 pairs. The 8-ms excitation pre-trigger,
% however, is now part of every TR and must be included in TR filling.
tExBlock = trigAdvance + tExwd;
tex = tExBlock + tSpex;
tref = TE1;                 % one complete refocusing/echo period
tend = tRefwd + tSp;        % final gradient-only termination

tETrain = tex + necho*tref + tend;
TRfill = (TR - Nslices*tETrain)/Nslices;
TRfill = system.gradRasterTime * round(TRfill/system.gradRasterTime);

if TRfill < 0
    TRfill = 1e-3;
    disp(strcat('Warning!!! TR too short, adapted to include all slices to : ', ...
        num2str(1000*Nslices*(tETrain+TRfill)), ' ms'));
else
    disp(strcat('TRfill : ', num2str(1000*TRfill), ' ms'));
end

delayTR = mr.makeDelay(TRfill);

fprintf('Active echo-train duration        = %.3f ms\n', 1e3*tETrain);
fprintf('TR fill                           = %.3f ms\n', 1e3*TRfill);

%% Define sequence blocks
for kex = 0:nex % start at 0 to have one dummy
    for s = 1:Nslices
        % Slice position / RF phase offsets
        zoff = sliceThickness*(s-1-(Nslices-1)/2);

        rfex.freqOffset = GSex.amplitude*zoff;
        rfex.phaseOffset = rfex_phase - 2*pi*rfex.freqOffset*mr.calcRfCenter(rfex);

        % Copy slice offsets/phases into both delayed refocusing RF templates
        rfref_first.freqOffset = GSref.amplitude*zoff;
        rfref_first.phaseOffset = rfref_phase - 2*pi*rfref_first.freqOffset*mr.calcRfCenter(rfref_first);

        rfref_next.freqOffset = GSref.amplitude*zoff;
        rfref_next.phaseOffset = rfref_phase - 2*pi*rfref_next.freqOffset*mr.calcRfCenter(rfref_next);

        % 90-deg excitation: trigger and RF are in the SAME block.
        seq.addBlock(GS12, trig_Ex, rfex);

        % First refocusing pulse: GS3+GS4 merged, trigger and RF in SAME block.
        % GR3 ends at zero after tSpex; the block then continues through RF.
        seq.addBlock(GS34, GR3, trig_RefFirst, rfref_first);

        for kech = 1:necho
            if (kex > 0)
                phaseArea = phaseAreas(kech,kex);
            else
                phaseArea = 0;
            end

            GPpre = mr.makeTrapezoid('y', system, ...
                'Area', phaseArea, 'Duration', tSp, 'riseTime', dG);
            GPrew = mr.makeTrapezoid('y', system, ...
                'Area', -phaseArea, 'Duration', tSp, 'riseTime', dG);

            % After the already-applied refocusing pulse: crusher + PE
            seq.addBlock(GS5, GR5, GPpre);

            % Echo readout
            if (kex > 0)
                seq.addBlock(GR6, adc);
            else
                seq.addBlock(GR6);
            end

            if kech < necho
                % Rewind current echo and simultaneously prepare/apply the
                % NEXT refocusing pulse. The trigger remains one unsplit event
                % in exactly the same block as that RF pulse.
                seq.addBlock(GS74, GR7, GPrew, trig_RefNext, rfref_next);
            else
                % Last echo: no further RF pulse. Finish exactly as in the
                % original sequence, bringing gradients safely to zero.
                seq.addBlock(GS7, GR7, GPrew);
            end
        end

        % Final gradient-only termination (no additional RF pulse)
        seq.addBlock(GS4);
        seq.addBlock(GS5);
        seq.addBlock(delayTR);
    end
end

%% Check timing
[ok, error_report] = seq.checkTiming;

if ok
    fprintf('Timing check passed successfully\n');
else
    fprintf('Timing check failed! Error listing follows:\n');
    fprintf([error_report{:}]);
    fprintf('\n');
end

%% k-space trajectory calculation
[ktraj_adc, t_adc, ktraj, t_ktraj, t_excitation, t_refocusing] = seq.calculateKspacePP();

%% Plot sequence
seq.plot();

% Adjust xlim as desired, for example:
xlim([2 2.06]);

%% Test report
% rep = seq.testReport;
% fprintf([rep{:}]);

%% Write to file
seq.write('TSE_optical_detuning.seq');
