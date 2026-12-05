; Windows-Installer (Inno Setup 6). Wird im GitHub-Workflow gebaut: iscc /DVersion=x.y.z tools\installer.iss
#ifndef Version
  #define Version "0.0.0"
#endif

[Setup]
AppId={{7C1F3A52-5E0B-4E55-9C1E-3A9F0B6D2E41}
AppName=aprogram
AppVersion={#Version}
AppPublisher=wrdmra
DefaultDirName={autopf}\aprogram
DefaultGroupName=aprogram
DisableProgramGroupPage=yes
; ohne Administratorrechte installierbar (dann in den Benutzerordner)
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
OutputDir=..\dist
OutputBaseFilename=aprogram-setup
SetupIconFile=icon.ico
UninstallDisplayIcon={app}\aprogram.exe
Compression=lzma2
SolidCompression=yes
ChangesAssociations=yes
WizardStyle=modern

[Languages]
Name: "de"; MessagesFile: "compiler:Languages\German.isl"

[Tasks]
Name: "desktopicon"; Description: "Verknüpfung auf dem Desktop"; Flags: unchecked

[Files]
Source: "..\dist\aprogram\*"; DestDir: "{app}"; Flags: recursesubdirs ignoreversion

[Icons]
Name: "{group}\aprogram"; Filename: "{app}\aprogram.exe"
Name: "{autodesktop}\aprogram"; Filename: "{app}\aprogram.exe"; Tasks: desktopicon

[Registry]
; .aprog-Dateien (gespeicherte Auswertungen) per Doppelklick öffnen
Root: HKA; Subkey: "Software\Classes\.aprog"; ValueType: string; ValueName: ""; ValueData: "aprogram.Auswertung"; Flags: uninsdeletevalue
Root: HKA; Subkey: "Software\Classes\aprogram.Auswertung"; ValueType: string; ValueName: ""; ValueData: "aprogram-Auswertung"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\aprogram.Auswertung\DefaultIcon"; ValueType: string; ValueName: ""; ValueData: "{app}\aprogram.exe,0"
Root: HKA; Subkey: "Software\Classes\aprogram.Auswertung\shell\open\command"; ValueType: string; ValueName: ""; ValueData: """{app}\aprogram.exe"" ""%1"""

[Run]
Filename: "{app}\aprogram.exe"; Description: "aprogram starten"; Flags: nowait postinstall skipifsilent
