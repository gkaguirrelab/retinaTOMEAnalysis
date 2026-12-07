clear

% Hard coded values
downSample = 0.05;
foveaDilate = 100;
newDim = 18000; % Dimensions of the density maps
pixelsperdegree = 642.7000;
paraFovealExtent = 2;
foveaIslandSizePixels = 20000;

% Create a map that will be used to filter "extreme" values
dParams = [1477 -0.3396 7846 -1.3049 629];
density = @(x) dParams(1).*exp(dParams(2).*x)+dParams(3).*exp(dParams(4).*x)+dParams(5);
[R,C] = ndgrid(1:newDim, 1:newDim);
R = R - newDim/2;
C = C - newDim/2;
r = sqrt(R.^2+C.^2) ./ pixelsperdegree;
r(r<1.25)=nan;

clear R C

% The overall result directory
dropboxBaseDir=fullfile(getpref('retinaTOMEAnalysis','dropboxBaseDir'));

% The local store for the foveated confocal maps
localStore = '/Users/aguirre/Desktop/Fouriest_Results_Local';

% Change to our working directory
cd(fullfile(dropboxBaseDir,'Connectome_AOmontages_images'))

% Turn off a warning
warning('off','MATLAB:dispatcher:UnresolvedFunctionHandle');
warning('off','signal:findpeaks:largeMinPeakHeight');

% Get a list of subjects with confocal and split data
confocalFiles = dir(fullfile(localStore, '**', 'confocal', 'Results_foveated', '*_confocal_Fouriest_Result.mat'));
splitFiles    = dir(fullfile(localStore, '**', 'split detection', 'Results_foveated', '*_split_Fouriest_Result.mat'));
keysConfocal = getParentDirs(confocalFiles);
keysSplit    = getParentDirs(splitFiles);
[~, idxConfocal, idxSplit] = intersect(keysConfocal, keysSplit, 'stable');
matchedConfocal = confocalFiles(idxConfocal);
matchedSplit    = splitFiles(idxSplit);
matchedTable = table( ...
    string(fullfile({matchedConfocal.folder}', {matchedConfocal.name}')), ...
    string(fullfile({matchedSplit.folder}',    {matchedSplit.name}')), ...
    'VariableNames', {'Confocal', 'SplitDetection'});

nSubs = size(matchedTable,1);

for dd = 1:2

    % Parameters for the two data types
    switch dd
        case 1
            tagName = '_confocal';
            maxThresh = density(r).*3;
        case 2
            tagName = '_split';
            maxThresh = density(r).*2;
    end

    % Loop over the result files
    for rr = 1:nSubs

        % Identify the next file
        fileName = matchedTable{rr,dd};

        % Extract the subject name
        tmp = strsplit(fileName,filesep);
        subName = tmp{end-3};

        % Some machinery to allow us to process just a few subjects at a
        % time
        %{
        if ~any(strcmp(subName,{'11002_OS'}))
            continue
        end
        %}

        % Report that we are about to process this subject
        fprintf([subName tagName '\n']);

        % Load the file
        load(fileName,'density_map','foveamask');

        % Determine if this a left or right eye
        if contains(subName,'OS')
            laterality = 'OS';
            polarToMeridian = {'Inferior','Temporal','Superior','Nasal'};
        elseif contains(subName,'OD')
            laterality = 'OD';
            polarToMeridian = {'Inferior','Nasal','Superior','Temporal'};
        else
            error(['Unable to determine laterality for ' resultFiles(rr).name]);
        end

        % Detect the special case of subject 11051, who wore a -8.5 D
        % spectacle lens during collection of their adaptive optics images.
        % Need to adjust for spectacle magnification
        if strcmp(subName,'11051_OS') || strcmp(subName,'11051_OD')
            % Need to resize the density_map, and the foveamask, and adjust
            % the fovea_coords
            sg = createSceneGeometry(...
                'sphericalAmetropia',-8.5000,...
                'axialLength',25.9250,...
                'spectacleLens',-8.5);
            magFactor = 1/sg.refraction.cameraToRetina.magnification.spectacle;
            density_map = imresize(density_map,magFactor);
            foveamask = round(imresize(foveamask,magFactor));
        end

        % Find the fovea center by inspecting the density_map
        fovea_coords = findRingCenter(density_map);

        % Pad the density map so that it is square around the fovea_coords
        imsize = size(density_map);
        offset = round(newDim/2-fovea_coords);

        % Set up the density map
        imDensity = zeros(newDim,newDim);
        imDensity(1:imsize(1),1:imsize(2))=density_map;
        imDensity(isnan(imDensity))=0;
        imDensity(isinf(imDensity))=0;
        imDensity=imtranslate(imDensity,offset);
        imDensity(imDensity==0)=nan;

        % Show the initial density map
        figHandle = figure('Name',subName,'Position',  [100, 100, 800, 200]);
        subplot(1,3,1)
        imagesc(imDensity)
        hold on
        plot([1 newDim],round([newDim newDim]/2),'-r');
        plot(round([newDim newDim]/2),[1 newDim],'-r');
        axis square
        axis off
        title('centered')

        % Filter the map for extreme values
        imDensity(imDensity>maxThresh)=nan;

        % Show the filtered map
            subplot(1,3,2)
            imagesc(imDensity)
            hold on
            plot([1 newDim],round([newDim newDim]/2),'-r');
            plot(round([newDim newDim]/2),[1 newDim],'-r');
            axis square
            axis off
            title('filter periphery')

        % Translate and dilate the foveamask
        imFovea = zeros(newDim,newDim);
            imFovea(1:imsize(1),1:imsize(2))=single(~foveamask);
        imFovea=imtranslate(imFovea,offset);
        imFovea = imdilate(imFovea,strel('square',foveaDilate));

        % Down-sample the maps
        imDensity = imresize(imDensity,downSample);
        imFovea = imresize(imFovea,downSample);

        % Flip left eye density maps so they are pseudo-right eye
        if strcmp(laterality,'OS')
            imDensity = fliplr(imDensity);
            imFovea = fliplr(imFovea);
        end

        % Create polar maps
        polarDensity = convertImageMapToPolarMap(imDensity);
        polarFovea = convertImageMapToPolarMap(imFovea);
        polarDim = newDim*downSample*2-1;

        % Show the polar density map pre filtering
            subplot(1,3,3)
        imagesc(polarDensity)
        axis square
        axis off
        title('filter center; polar')

        % Calculate the support in degrees for the polar image
        supportDeg = (1:polarDim)./(pixelsperdegree*downSample*4);

        % Remove decreasing components close to the fovea in the confocal
        % images
        supportDegIdx = find(supportDeg>paraFovealExtent,1);
        threshIdx = ones(1,size(polarDensity,1));

        for nn=1:size(polarDensity,1)

            % Density for this polar angle
            myVec = polarDensity(nn,1:supportDegIdx);

            [~,idx] = findpeaks(myVec,'MinPeakHeight',4e3,'MinPeakProminence',500,'MinPeakWidth',10,'NPeaks',3);

            % Couldn't find a peak. Try this method instead
            if isempty(idx)
                stillSearching = true;
                idx = 1;
                while stillSearching
                    if myVec(idx) > max(myVec(idx+1:end))
                        stillSearching = false;
                    else
                        idx=idx+1;
                        if idx==length(myVec)
                            stillSearching = false;
                        end
                    end
                end
            end

            % Store the ridge index
            threshIdx(nn)=idx(end)-1;

        end

        % Add the filtering ridge
        hold on
        plot(threshIdx,1:size(polarDensity,1),'-r');
        drawnow

        % Apply the filtering
        for nn=1:size(polarDensity,1)
            polarDensity(nn,1:threshIdx(nn))=nan;
        end

        % Store the data
        data = [];
        data.meta.subName = subName;
        data.meta.tagName = tagName;
        data.meta.filename = fileName;
        data.meta.laterality = laterality;
        data.meta.downSample = downSample;
        data.meta.foveaCoords = fovea_coords;
        data.meta.foveaDilate = foveaDilate;
        data.meta.supportDegDelta = supportDeg(1);
        data.imDensity = imDensity;
        data.polarDensity = polarDensity;

        % Save the data file
        fileName = fullfile('densityAnalysis','processedSubjectData',[subName tagName '.mat']);
        save(fileName,'data','-v7.3');

        % Save the diagnostic image
        fileName = fullfile('densityAnalysis','processedSubjectData',[subName tagName '.png']);
        saveas(figHandle,fileName)

        % Clear the data file and the fovea_coords
        clear density_map foveamask data fovea_coords imDensity polarDensity

        % Close the figure
        close(figHandle)

    end

end

% Turn on a warning
warning('on','MATLAB:dispatcher:UnresolvedFunctionHandle');



% --- helper function ---
function keys = getParentDirs(fileStructs)
n = numel(fileStructs);
keys = strings(n, 1);
for i = 1:n
    keys(i) = string(fileparts(fileparts(fileStructs(i).folder)));
end
end