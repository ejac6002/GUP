-- Unused. The Dock app is packaging/mac_launcher.c, compiled into the bundle.
-- This script used to start Python as a second process, which left an idle
-- applet beside a Dock icon named Python.
on run
	set appPath to POSIX path of (path to me)
	set projectPath to do shell script "dirname \"$(/usr/bin/python3 -c 'import os,sys; print(os.path.realpath(sys.argv[1]))' " & quoted form of appPath & ")\""
	set launcher to projectPath & "/source/run_app.sh"
	set homePath to POSIX path of (path to home folder)
	if homePath ends with "/" then set homePath to text 1 thru -2 of homePath
	set logPath to homePath & "/Library/Logs/GenomicUniquityPipeline.log"
	do shell script "mkdir -p " & quoted form of (homePath & "/Library/Logs") & " && /bin/bash " & quoted form of launcher & " >> " & quoted form of logPath & " 2>&1"
end run
