function retinaTOMEAnalysisLocalHook
% retinaTOMEAnalysisLocalHook - Configure things for working on OneLight projects.
%
% For use with the ToolboxToolbox.  If you copy this into your
% ToolboxToolbox localToolboxHooks directory (by default,
% ~/localToolboxHooks) and delete "LocalHooksTemplate" from the filename,
% this will get run when you execute tbUse({'retinaTOMEAnalysisConfig'}) to set up for
% this project.  You then edit your local copy to match your local machine.
%
% The main thing that this does is define Matlab preferences that specify input and output
% directories.
%
% You will need to edit the project location and i/o directory locations
% to match what is true on your computer.

 
%% Define project
projectName = 'retinaTOMEAnalysis';
  
%% Clear out old preferences
if (ispref(projectName))
    rmpref(projectName);
end
 
%% Specify project location
projectBaseDir = tbLocateProject(projectName);

% Get the DropBox path
dropboxBaseDir = '';
if ismac
    dbJsonConfigFile = '~/.dropbox/info.json';
    fid = fopen(dbJsonConfigFile);
    if fid == -1
        warning('DropBox does not appear to be installed on this computer')
    else
        raw = fread(fid,inf);
        str = char(raw');
        fclose(fid);
        val = jsondecode(str);
        dropboxBaseDir = val.business.path;
    end
else
    error('Need to set up DropBox path finding for non-Mac machine')
end

%% Set preferences for project output
setpref(projectName,'dropboxBaseDir',dropboxBaseDir); % main directory path 
setpref(projectName,'projectBaseDir',projectBaseDir); % main directory path 

%% Set the vlfeatroot
% vlfeat is a compiled library of vision algorithms. Download the latest
% version from vlfeat.org. Unpack within userpath/src/. Update the version
% ID in the vlfeatroot variable below.
%
% Under Mac OS X Catalina, mex files may need to be explicitly whitelisted
% to pass the GateKeeper code sign check. The following command can be
% issued in the terminal to whitelist a directory of code
%{
    sudo xattr -r -d com.apple.quarantine /path/to/directory
%}
VLFEATROOT = fullfile(userpath(),'src','vlfeat-0.9.21');
try
    run(fullfile(VLFEATROOT,'toolbox','vl_setup'));
    fprintf('**********************\n');
    fprintf('vlfeat version: ');
    vl_version
    fprintf('**********************\n');
catch
    error('vlfeat is not installed. Check retinaTOMEAnalysisLocalHook for instructions.');
end

end