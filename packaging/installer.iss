; Makes MSMatchView-Setup.exe with Inno Setup. It installs for one user, so no administrator password is needed.
; iscc /DVersion=1.3.2 packaging\installer.iss
[Setup]
AppId={{6E0B6B5B-6F0E-4C39-9C55-0D7B2E5F3A41}
AppName=MSMatchView
AppVersion={#Version}
AppVerName=MSMatchView {#Version} (beta)
AppPublisher=thealchemist26
AppPublisherURL=https://github.com/thealchemist26/MSMatchView
DefaultDirName={autopf}\MSMatchView
DisableProgramGroupPage=yes
DisableDirPage=auto
PrivilegesRequired=lowest
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
SourceDir=..
OutputDir=dist
OutputBaseFilename=MSMatchView-Setup
SetupIconFile=packaging\icon.ico
UninstallDisplayIcon={app}\MSMatchView.exe
WizardStyle=modern
Compression=lzma2
SolidCompression=yes

[InstallDelete]
Type: filesandordirs; Name: "{app}\_internal"

[Tasks]
Name: desktopicon; Description: "Put an icon on the desktop"

[Files]
Source: "dist\MSMatchView\*"; DestDir: "{app}"; Flags: recursesubdirs ignoreversion

[Icons]
Name: "{autoprograms}\MSMatchView"; Filename: "{app}\MSMatchView.exe"
Name: "{autodesktop}\MSMatchView"; Filename: "{app}\MSMatchView.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\MSMatchView.exe"; Description: "Open MSMatchView"; Flags: nowait postinstall skipifsilent
