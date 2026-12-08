close all; clc; clearvars;
ColumnProperties{1}.DirectoryName = ["../230323/CamA", "../230323/CamB", "../230323/CamC"];

ColumnProperties{1}.Times = [520];
ColumnProperties{1}.Field = 'image';
ColumnProperties{1}.Type = "lab";
ColumnProperties{1}.FNameBase = 'output_####.dfi'; % exp files have image as 3rd field, piv have vorty
ColumnProperties{1}.wildcard = '####';
%ColumnProperties{1}.Index = 3;
ColumnProperties{1}.xlimits = [4 7];
c_range = [0 255];            % exp image
labelled_columns = 1;       % only the lab column gets a colourbar
ylims = [0.0 0.3];          % shared y-axis limits

figure;
ax = plot_timeslices(ColumnProperties, c_range, labelled_columns, ylims);


%% TODO: add saving figures