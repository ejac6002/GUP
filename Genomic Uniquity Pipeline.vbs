' Opens the window. This file is not a command prompt.
Set fso = CreateObject("Scripting.FileSystemObject")
Set shell = CreateObject("WScript.Shell")
root = fso.GetParentFolderName(WScript.ScriptFullName)
pythonw = root & "\.venv\Scripts\pythonw.exe"
If Not fso.FileExists(pythonw) Then
    MsgBox "Genomic Uniquity Pipeline is not installed yet." & vbCrLf & vbCrLf & "Double-click Windows Install.", vbCritical, "Genomic Uniquity Pipeline"
    WScript.Quit 1
End If
Set env = shell.Environment("Process")
env("PATH") = root & "\tools\win64;" & env("PATH")
env("PYTHONPATH") = root & "\src;" & env("PYTHONPATH")
shell.CurrentDirectory = root
shell.Run """" & pythonw & """ -m genomic_uniquity_pipeline.app", 1, False
