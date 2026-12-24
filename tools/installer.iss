; Windows-Installer (Inno Setup 6). Wird im GitHub-Workflow gebaut: iscc /DVersion=x.y.z tools\installer.iss
#ifndef Version
  #define Version "0.0.0"
#endif

[Setup]
AppId={{7C1F3A52-5E0B-4E55-9C1E-3A9F0B6D2E41}
AppName=Peakwerk
AppVersion={#Version}
AppPublisher=wrdmra
DefaultDirName={autopf}\Peakwerk
DefaultGroupName=Peakwerk
DisableProgramGroupPage=yes
; ohne Administratorrechte installierbar (dann in den Benutzerordner)
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
OutputDir=..\dist
OutputBaseFilename=peakwerk-setup
SetupIconFile=icon.ico
UninstallDisplayIcon={app}\peakwerk.exe
Compression=lzma2
SolidCompression=yes
ChangesAssociations=yes
WizardStyle=modern

[Languages]
Name: "de"; MessagesFile: "compiler:Languages\German.isl"

[Tasks]
Name: "desktopicon"; Description: "Verknüpfung auf dem Desktop"; Flags: unchecked

[Files]
Source: "..\dist\peakwerk\*"; DestDir: "{app}"; Flags: recursesubdirs ignoreversion

[InstallDelete]
; Update von aprogram (gleiche AppId): alte Programmdatei und Verknüpfungen entfernen
Type: files; Name: "{app}\aprogram.exe"
Type: files; Name: "{group}\aprogram.lnk"
Type: files; Name: "{autodesktop}\aprogram.lnk"
Type: files; Name: "{autoprograms}\aprogram.lnk"

[Icons]
Name: "{group}\Peakwerk"; Filename: "{app}\peakwerk.exe"
Name: "{autodesktop}\Peakwerk"; Filename: "{app}\peakwerk.exe"; Tasks: desktopicon

[Registry]
; alte Dateityp-Klasse aus aprogram entfernen
Root: HKA; Subkey: "Software\Classes\aprogram.Auswertung"; Flags: dontcreatekey deletekey
; .aprog-Dateien (gespeicherte Auswertungen) per Doppelklick öffnen
Root: HKA; Subkey: "Software\Classes\.aprog"; ValueType: string; ValueName: ""; ValueData: "Peakwerk.Auswertung"; Flags: uninsdeletevalue
Root: HKA; Subkey: "Software\Classes\Peakwerk.Auswertung"; ValueType: string; ValueName: ""; ValueData: "Peakwerk-Auswertung"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\Peakwerk.Auswertung\DefaultIcon"; ValueType: string; ValueName: ""; ValueData: "{app}\peakwerk.exe,0"
Root: HKA; Subkey: "Software\Classes\Peakwerk.Auswertung\shell\open\command"; ValueType: string; ValueName: ""; ValueData: """{app}\peakwerk.exe"" ""%1"""

[Run]
Filename: "{app}\peakwerk.exe"; Description: "Peakwerk starten"; Flags: nowait postinstall skipifsilent
; Update aus dem Programm heraus (peakwerk/update.py): danach wieder öffnen; stille Installation von Hand startet nichts
Filename: "{app}\peakwerk.exe"; Flags: nowait skipifnotsilent runasoriginaluser; Check: Neustart

[Code]
function Neustart: Boolean;
begin
  Result := ExpandConstant('{param:NEUSTART|0}') = '1';
end;
