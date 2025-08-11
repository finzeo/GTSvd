USFDIR := ../../../userfuns
#w Make the Emacs tags 
tags:
	$(MAKE) -C $(USFDIR) tags
	etags *.hpp *.cpp --include=$(realpath $(USFDIR))
