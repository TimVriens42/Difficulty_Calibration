load(fullfile("Raw_data.mat"),'rawdata')
calibrate_to = 0.7;


diffprior = 0;
diffposterior = 0;
counter = 1;

for part = 1:length(rawdata)
    if isempty(rawdata{part})
        continue
    end
    % If data exists
    % Calculate accuracy difference with 70% prior to calibration
    dattouse = rawdata{part}.calibrationtest;
    accprior = mean(dattouse.Var8(1:20));
    accposterior = mean(dattouse.Var8(21:40));
    diffprior(counter) = abs(accprior-calibrate_to); % Store distance to calibrate goal prior to calibration
    diffposterior(counter) = abs(accposterior-calibrate_to); % Store distance to calibrate goal prior to calibration
    accpriorarr(counter) = accprior;
    accposteriorarr(counter) = accposterior;
    counter = counter+1;
end

[~,pval_effect_calibration_on_difference,~,stats_effect_calibration_on_difference]=ttest(diffprior,diffposterior);

means = [mean(diffprior),mean(diffposterior)];
stds = [std(diffprior),std(diffposterior)];
sems = stds./sqrt(length(diffposterior));

% Generate figure
f = figure;
hold on
title('Effect of calibratrion on accuracy difference')
% Add each individual participant
for part = 1:length(diffprior)
    % Plot specific participants individually
    plot([diffprior(part),diffposterior(part)],color=[0.8,0.8,0.8],LineWidth=0.15);
    plot([diffprior(part),diffposterior(part)],'.',color=[0.4,0.4,0.4],LineWidth=0.5);
end
errorbar(means,sems,Color=[0,0,0],LineWidth=1)
xticks([1,2])
xlim([0.5,2.5])
%ylim([0,1])
xticklabels({'Before calibration','After calibration'})
ylabel('Difference from target accuracy')

box("off")
saveas(f,fullfile('Figures','Calibration_difference_from_optimal.png'))
close(f)

[~,pval_effect_calibration_absolute_accuracy,~,stats_effect_calibration_absolute_accuracy]=ttest(accpriorarr,accposteriorarr);

means = [mean(accpriorarr),mean(accposteriorarr)];
stds = [std(accpriorarr),std(accposteriorarr)];
sems = stds./sqrt(length(accpriorarr));

% Generate figures
f = figure;
hold on
title('Effect of calibration on accuracy')
% Add each individual participant
for part = 1:length(diffprior)
    % Plot specific participants individually
    plot([accpriorarr(part),accposteriorarr(part)],color=[0.8,0.8,0.8],LineWidth=0.15);
    plot([accpriorarr(part),accposteriorarr(part)],'.',color=[0.4,0.4,0.4],LineWidth=0.5);
end
errorbar(means,sems,Color=[0,0,0],LineWidth=1)
plot([0,3],[0.7,0.7],Color=[1,0,0])
xticks([1,2])
xlim([0.5,2.5])
ylim([0,1])
xticklabels({'Before calibration','After calibration'})
ylabel('Accuracy')

box("off")
saveas(f,fullfile('Figures','Calibration_accuracy.png'))
close(f)

[PM_p,PM_t] = pitman_morgan_test(accpriorarr',accposteriorarr');

