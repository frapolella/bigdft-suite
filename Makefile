
        #This Makefile is automatically generated from the BigDFT installer to avoid the calling to
        #the installer again for future action on this build
        #Clearly such actions only _assume_ that the build is fully functional and almost nothing
        #can be done with this file if a problem might arise.
        #Otherwise stated: this is an automatic message, please do not reply.
all: build
        
startover:  
	/opt/physique/developpement/BigDFT/Installer.py startover spred -y
dist:  
	/opt/physique/developpement/BigDFT/Installer.py dist spred -y
autogen:  
	/opt/physique/developpement/BigDFT/Installer.py autogen spred -y
cleanone:  
	/opt/physique/developpement/BigDFT/Installer.py cleanone spred -y
update:  
	/opt/physique/developpement/BigDFT/Installer.py update spred -y
buildone:  
	/opt/physique/developpement/BigDFT/Installer.py buildone spred -y
check:  
	/opt/physique/developpement/BigDFT/Installer.py check spred -y
dry_run:  
	/opt/physique/developpement/BigDFT/Installer.py dry_run spred -y
make:  
	/opt/physique/developpement/BigDFT/Installer.py make spred -y
build:  
	/opt/physique/developpement/BigDFT/Installer.py build spred -y
clean:  
	/opt/physique/developpement/BigDFT/Installer.py clean spred -y
link:  
	/opt/physique/developpement/BigDFT/Installer.py link spred -y
