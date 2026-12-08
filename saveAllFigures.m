function saveAllFigures(outputFolder, format, resolution)
% SAVEALLFIGURES Saves all open MATLAB figures as high-resolution images.
%
% Usage:
%   saveAllFigures()                        % Saves to current folder as 300 DPI PNGs
%   saveAllFigures('C:\MyFigures')          % Saves to specific folder
%   saveAllFigures('C:\MyFigures', 'jpg')   % Saves as JPEGs
%   saveAllFigures('C:\MyFigures', 'pdf', 600) % Saves as 600 DPI PDFs

    % Set default arguments if not provided
    if nargin < 1 || isempty(outputFolder)
        outputFolder = pwd; % Defaults to current working directory
    end
    if nargin < 2 || isempty(format)
        format = 'png';     % Defaults to PNG
    end
    if nargin < 3 || isempty(resolution)
        resolution = 300;   % Defaults to 300 DPI
    end

    % Create the destination folder if it doesn't exist
    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end

    % Find all open figures
    figList = findall(0, 'Type', 'figure');
    
    if isempty(figList)
        disp('No open figures found to save.');
        return;
    end

    % Loop through and export each figure as an image
    for i = 1:length(figList)
        figHandle = figList(i);
        
        % Use the figure's custom 'Name' property if it has one; otherwise use its number
        if ~isempty(figHandle.Name)
            % Remove characters that are invalid in file names
            cleanName = regexprep(figHandle.Name, '[<>:"/\\|?*]', '_');
            fileName = sprintf('Fig%d_%s', figHandle.Number, cleanName);
        else
            fileName = sprintf('Figure_%d', figHandle.Number);
        end
        
        fullPath = fullfile(outputFolder, [fileName '.' format]);
        
        % Export high-res image (requires MATLAB R2020a or newer)
        if ~isempty(figHandle.Children)
            exportgraphics(figHandle, fullPath, 'Resolution', resolution);
        else
            saveas(figHandle, fullPath);
        end
    end
    
    fprintf('Successfully saved %d figure(s) to %s\n', length(figList), outputFolder);
end
