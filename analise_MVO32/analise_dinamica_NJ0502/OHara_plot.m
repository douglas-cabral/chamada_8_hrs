function varargout = OHara_plot
% OHara_plot plots the pilot opinion contours for the short-period mode that
% resulted from the work of O'Hara (1967) (Figure 4 of the paper)
% 
% Author of the original function: Antônio B. G. Neto, ITA, Brazil, 2018-10-30
% 
% Simply call OHara_plot in the command window, script or function
% Alternatively, you may include a single output as in:
% fig_handle = OHara_plot;
% fig_handle will then return the handle to the figure object that was
% created by OHara_plot
% 
% The data points of this function were obtained from the original plot
% in O'Hara (1967), using the on-line tool WebPlotDigitizer:
% https://apps.automeris.io/wpd/
% 
% Reference:
% O'HARA, F. Handling Criteria. Journal of the Royal Aeronautical
%     Society, v. 71, n. 676, p. 271-291, 1967.

poor_points = [
0.36438, 5.2035
0.33876, 5.0514
0.31495, 4.8885
0.29089, 4.6876
0.26782, 4.4000
0.25488, 4.1830
0.24179, 3.8955
0.23477, 3.6298
0.23253, 3.3858
0.23261, 3.1907
0.23718, 2.9469
0.24224, 2.7790
0.25134, 2.5948
0.26162, 2.4712
0.27416, 2.3351
0.28824, 2.2052
0.30202, 2.1133
0.31330, 2.0484
0.33712, 1.9574
0.35915, 1.8864
0.38903, 1.8163
0.42138, 1.7624
0.46408, 1.7087
0.50769, 1.6765
0.57036, 1.6608
0.64932, 1.6722
0.72458, 1.6998
0.79523, 1.7327
0.86985, 1.7819
0.96099, 1.8420
1.05463, 1.9128
1.14969, 1.9999
1.22043, 2.0815
1.31282, 2.1848
1.43102, 2.3261
];

acc_cont_points = [
0.63111, 4.7778
0.58278, 4.7115
0.53815, 4.6361
0.50694, 4.5708
0.46814, 4.4621
0.44543, 4.3860
0.41138, 4.2230
0.38628, 4.0818
0.36515, 3.9298
0.34979, 3.7779
0.33620, 3.6151
0.32748, 3.4307
0.32756, 3.2735
0.33095, 3.0784
0.33548, 2.9105
0.34461, 2.7588
0.35993, 2.5802
0.38352, 2.4070
0.40997, 2.2881
0.43968, 2.2016
0.48104, 2.1153
0.51758, 2.0723
0.56434, 2.0456
0.60718, 2.0296
0.67085, 2.0518
0.75859, 2.1119
0.85210, 2.1883
0.93822, 2.2700
1.01937, 2.3680
1.10019, 2.4713
1.16402, 2.5474
1.24793, 2.6778
1.33783, 2.8299
1.43413, 3.0199
1.50210, 3.1733
1.55240, 3.3400
1.60960, 3.5678
1.64070, 3.7521
1.65190, 3.9690    
];

acc_dotted_points = [
0.63111, 4.7778
0.67446, 4.8214
0.75512, 4.8707
0.84262, 4.9145
0.94033, 4.9150
1.03896, 4.9155
1.17900, 4.8664
1.29413, 4.7980
1.39264, 4.6783
1.46902, 4.5593
1.52910, 4.4294
1.57590, 4.3103
1.61880, 4.1478
1.64080, 4.0449
1.65190, 3.9690    
];

sat_points = [
0.75650, 3.7704
0.69157, 3.7484
0.62600, 3.6720
0.56667, 3.5686
0.50961, 3.4164
0.46753, 3.2588
0.44638, 3.1014
0.43768, 2.9333
0.44218, 2.7816
0.45271, 2.6300
0.47595, 2.5109
0.51047, 2.3974
0.56406, 2.3437
0.59887, 2.3277
0.65946, 2.3498
0.72615, 2.3990
0.78377, 2.4644
0.84877, 2.5406
0.92830, 2.6656
0.99525, 2.7744
1.05636, 2.9264
1.08457, 3.0728
1.09517, 3.2246
1.08403, 3.3709
1.05186, 3.4955
0.99719, 3.5982
0.92982, 3.6792
0.85273, 3.7384
0.79519, 3.7652
0.75650, 3.7704
];

cc = lines(3);

fig_handle = figure;
semilogx(sat_points(:,1),sat_points(:,2),'LineWidth',1,'Color',cc(1,:));
hold on
semilogx(acc_cont_points(:,1),acc_cont_points(:,2),'LineWidth',1,'Color',cc(2,:))
semilogx(acc_dotted_points(:,1),acc_dotted_points(:,2),':','LineWidth',1,'Color',cc(2,:))
semilogx(poor_points(:,1),poor_points(:,2),'LineWidth',1,'Color',cc(3,:))
xlim([0.1 4])
ylim([0 6])
xlabel('\zeta_{sp}')
ylabel('\omega_{n,sp} [rad/s]')
[val,i] = max(sat_points(:,2));
text(sat_points(i,1)-0.22,val-0.6,{'Satisfactory',' '},'Color',cc(1,:))
[val,i] = max(acc_cont_points(:,1));
text(val-1.13,acc_cont_points(i,2)+0.42,{'  Acceptable'},'Color',cc(2,:))
[val,i] = max(poor_points(:,1));
text(val-1.14,poor_points(i,2)+2.1,'  Poor','Color',cc(3,:))
text(0.2,1.0,'Unacceptable')
plot(0.7,3.0,'o','Color',[0.6 0.6 0.6],'MarkerFaceColor',[0.6 0.6 0.6])
semilogx([0.7 0.7],[0 3.0],'--','Color',[0.6 0.6 0.6])
semilogx([0.1 0.7],[3.0 3.0],'--','Color',[0.6 0.6 0.6])
set(gca,'XTick',[0.1:0.1:1.0 2.0 3.0 4.0])
set(gca,'XTickLabel',{'0.1' '' '' '' '0.5' '' '0.7' '' '' '1.0' '2.0' '3.0' '4.0'})

if nargout == 1
    varargout{1} = fig_handle;
end