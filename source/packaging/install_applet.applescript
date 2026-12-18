-- Double-click installer. The project folder is the folder that contains this app.
-- install.sh does the work and asks the Desktop and open-app questions as windows.
on run
	set appPath to POSIX path of (path to me)
	set projectPath to do shell script "dirname " & quoted form of appPath
	set installer to projectPath & "/source/packaging/mac/install.sh"
	try
		display dialog "This installs Genomic Uniquity Pipeline and the tools it needs: GenMap, Primer3, SeqKit, and BLAST. It does not download genomes or old results." buttons {"Cancel", "Continue"} default button "Continue" cancel button "Cancel" with title "Genomic Uniquity Pipeline"
	on error
		return
	end try
	try
		do shell script "/bin/bash " & quoted form of installer & " --gui"
	on error errMsg number errNum
		if errNum is -128 then return
		display dialog errMsg buttons {"OK"} default button "OK" with title "The install stopped"
	end try
end run
