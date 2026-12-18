' Opens the window. The Start menu shortcut points here.
Set fso = CreateObject("Scripting.FileSystemObject")
Set shell = CreateObject("WScript.Shell")
root = fso.GetParentFolderName(WScript.ScriptFullName)
Do While Not fso.FileExists(root & "\Windows Install.bat")
    parent = fso.GetParentFolderName(root)
    If parent = root Or parent = "" Then
        MsgBox "The project folder was not found." & vbCrLf & vbCrLf & "Keep this file inside the downloaded project, then open Genomic Uniquity Pipeline from the Start menu.", vbCritical, "Genomic Uniquity Pipeline"
        WScript.Quit 1
    End If
    root = parent
Loop
pythonw = root & "\.venv\Scripts\pythonw.exe"
If Not fso.FileExists(pythonw) Then
    MsgBox "Genomic Uniquity Pipeline is not installed yet." & vbCrLf & vbCrLf & "Double-click Windows Install.", vbCritical, "Genomic Uniquity Pipeline"
    WScript.Quit 1
End If
Set env = shell.Environment("Process")
env.Item("PATH") = root & "\tools\win64;" & env.Item("PATH")
env.Item("PYTHONPATH") = root & "\source\src;" & env.Item("PYTHONPATH")
shell.CurrentDirectory = root
command = Chr(34) & pythonw & Chr(34) & " -m genomic_uniquity_pipeline.app"
shell.Run command, 1, False
