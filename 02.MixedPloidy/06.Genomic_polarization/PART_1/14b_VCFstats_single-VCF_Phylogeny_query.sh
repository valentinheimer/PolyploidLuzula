#!/bin/bash
#
#$ -N VCFStats
#$ -l h_vmem=6G
#$ -q std.q
#$ -pe openmp 2-6
#$ -cwd
#$ -M valentin.heimer@uibk.ac.at
#$ -m e




#remember initial path
SRCDIR_INI=$(pwd)                                           	

SNIC_TMP=/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv/tmp






#input file

#read input folder
GO_AA=${1:?msg}		
    
#sample name
SNAME=${2:?msg}		

#output folder
RR=${3:?msg}	            

#ploidy
SPLOIDY=${4:?msg}



#output file (root name)
outFile_root=${SNAME}_vcfStats







echo
echo $SNAME
echo $GO_AA
echo "Ploidy:" $SPLOIDY
echo






# input files
GO_VCF[1]=${SNAME}_snps-filtered_tranche_2_PHYLO-CLEAN.vcf.gz
GO_VCF[2]=${SNAME}_indels-filtered_tranche_2_PHYLO.vcf.gz






##### exclude non-variant sites and sites that FAILED
echo
for n in `seq 1 1 2`; do 		# this loop will also remove 'N' and complex substitutions shown in field 4 of the VCF file
   zcat $GO_AA/${GO_VCF[$n]} | grep -v '^#' | grep PASS > $SNIC_TMP/${SNAME}__aux_pass0.${n}.txt
   awk '$5 != "." { print $0 }' $SNIC_TMP/${SNAME}__aux_pass0.${n}.txt > $SNIC_TMP/${SNAME}__aux_pass1.txt
   awk '$5 != "*" { print $0 }' $SNIC_TMP/${SNAME}__aux_pass1.txt > $SNIC_TMP/${SNAME}__aux_pass.${n}.txt
done


## Number of variants
echo
NVAR_SNP="$(cat $SNIC_TMP/${SNAME}__aux_pass.1.txt | wc -l)"
NVAR_INDELS="$(cat $SNIC_TMP/${SNAME}__aux_pass.2.txt | wc -l)"
echo "NVAR_SNP:" $NVAR_SNP
echo "NVAR_INDELS" $NVAR_INDELS




################################## Produce stats for VCF file (do this for SNPs only)


#### Read depth for all positions listed in VCF file (includes variant, invariant, and missing sites; includes PASS and FAIL)
echo
zcat $GO_AA/${GO_VCF[1]} | vcftools --vcf - --depth -c > $RR/${SNAME}_depth_summary_ALLsites.txt

# Notes:
# -c 	output to stdout

echo
RD_avg_AllSites="$(cat $RR/${SNAME}_depth_summary_ALLsites.txt | tail -1 | cut -f3)"
echo "RD_avg_AllSites (all sites):" $RD_avg_AllSites




#### Read depth for PASS positions ONLY listed in VCF file (includes variant, invariant, but excludes missing sites and FAIL sites)
echo
zcat $GO_AA/${GO_VCF[1]} | grep '^#' > $SNIC_TMP/${SNAME}__headers.txt
cat $SNIC_TMP/${SNAME}__headers.txt $SNIC_TMP/${SNAME}__aux_pass0.1.txt > $SNIC_TMP/${SNAME}__aux_pass0.1.DP.txt
cat $SNIC_TMP/${SNAME}__aux_pass0.1.DP.txt | vcftools --vcf - --depth -c > $RR/${SNAME}_depth_summary_PASS.txt

# Notes:
# -c 	output to stdout

echo
RD_avg_PASS="$(cat $RR/${SNAME}_depth_summary_PASS.txt | tail -1 | cut -f3)"
echo "RD_avg_PASS (PASS sites only):" $RD_avg_PASS




###
echo
if [[ $SPLOIDY = "2" ]] ; then

	### diploid
	
        # Collect stats for all variants
	    cat $SNIC_TMP/${SNAME}__aux_pass.1.txt | grep -oE "([0-4]/[0-4])" | sort | uniq -c > $SNIC_TMP/${outFile_root}_RAW.txt

        # remove spaces beggining of each line
        sed -i 's/^ *//' $SNIC_TMP/${outFile_root}_RAW.txt

        # remove invariant (0/0)
        cat $SNIC_TMP/${outFile_root}_RAW.txt | grep -v "0/0" > $SNIC_TMP/${SNAME}__aux_RAW2.txt

        # homozygotes, individual variants
        aux_1="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '1/1' | wc -l)"
        if [ -z "$aux_1" ] ; then							# checks whether variable is empty
             var_11="0"									# if empty
        else
             var_11="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '1/1' | cut -f1 -d' ')"	# if not empty
        fi

        echo "var_11" $var_11

        aux_2="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '2/2' | wc -l)"
        if [ -z "$aux_2" ] ; then
             var_22="0"
        else
             var_22="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '2/2' | cut -f1 -d' ')"
        fi

        echo "var_22" $var_22

        aux_3="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '3/3' | wc -l)"
        if [ -z "$aux_3" ] ; then
             var_33="0"
        else
             var_33="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '3/3' | cut -f1 -d' ')"
        fi

        echo "var_33" $var_33

        aux_4="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '4/4' | wc -l)"
        if [ -z "$aux_4" ] ; then
             var_44="0"
        else
             var_44="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '4/4' | cut -f1 -d' ')"
        fi

        echo "var_44" $var_44

        # Number of homozygotes, total
        N_HOMOZYGOTES="$(awk '{print $1+$2+$3+$4}' <<<"$var_11 $var_22 $var_33 $var_44")"
        echo "N_HOMOZYGOTES:" $N_HOMOZYGOTES

        # total number of variants
        TOTAL_V="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | cut -f1 -d' '  | paste -sd+ | bc)"
        echo "TOTAL_Variats:" $TOTAL_V

        # Proportion homozygotes
        aux_100="100"
        PROP_HOMOZYGOTES="$(awk '{print $1*$2/$3}' <<<"$aux_100 $N_HOMOZYGOTES $TOTAL_V")"
        echo "PROP_HOMOZYGOTES:" $PROP_HOMOZYGOTES

        # proportion heterozygotes
        PROP_HETEROZYGOTES="$(awk '{print $1-$2}' <<<"$aux_100 $PROP_HOMOZYGOTES")"
        echo "PROP_HETEROZYGOTES:" $PROP_HETEROZYGOTES


        #### Proportion Missing 
        NSITES="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | wc -l)"
        echo "Total number of sites:" $NSITES
        NMISSING="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | grep -E "([.]/[.])" | wc -l)"
        echo "Total number of missing sites:" $NMISSING
        PROP_MISSING="$(awk '{print $1*$2/$3}' <<<"$aux_100 $NMISSING $NSITES")"
        echo "PROP_MISSING:" $PROP_MISSING
		NPASS="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | cut -f7 | grep PASS | wc -l)"
		NFAIL="$(awk '{print $1-$2}' <<<"$NSITES $NPASS")"
		PROP_FAIL="$(awk '{print $1*$2/$3}' <<<"$aux_100 $NFAIL $NSITES")"
		echo "PROP_FAIL:" $PROP_FAIL 		# includes missing as well


fi


if [[ $SPLOIDY = "4" ]] ; then
	
	### tetraploid


    # Collect stats for all variants
    cat $SNIC_TMP/${SNAME}__aux_pass.1.txt | grep -oE "([0-4]/[0-4]/[0-4]/[0-4])"| sort | uniq -c > $SNIC_TMP/${outFile_root}_RAW.txt
	
    # remove spaces beggining of each line
    sed -i 's/^ *//' $SNIC_TMP/${outFile_root}_RAW.txt

    # remove invariant (0/0/0/0)
    cat $SNIC_TMP/${outFile_root}_RAW.txt | grep -v "0/0/0/0" > $SNIC_TMP/${SNAME}__aux_RAW2.txt

    # homozygotes, individual variants
    aux_1="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '1/1/1/1' | wc -l)"
    if [ -z "$aux_1" ] ; then							# checks whether variable is empty
         var_11="0"									# if empty
    else
         var_11="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '1/1/1/1' | cut -f1 -d' ')"	# if not empty
    fi

    echo "var_1111" $var_11

    aux_2="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '2/2/2/2' | wc -l)"
    if [ -z "$aux_2" ] ; then
         var_22="0"
    else
         var_22="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '2/2/2/2' | cut -f1 -d' ')"
    fi

    echo "var_2222" $var_22

    aux_3="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '3/3/3/3' | wc -l)"
    if [ -z "$aux_3" ] ; then
         var_33="0"
    else
         var_33="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '3/3/3/3' | cut -f1 -d' ')"
    fi

    echo "var_3333" $var_33

    aux_4="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '4/4/4/4' | wc -l)"
    if [ -z "$aux_4" ] ; then
         var_44="0"
    else
         var_44="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '4/4/4/4' | cut -f1 -d' ')"
    fi

    echo "var_4444" $var_44

    # Number of homozygotes, total
    N_HOMOZYGOTES="$(awk '{print $1+$2+$3+$4}' <<<"$var_11 $var_22 $var_33 $var_44")"
    echo "N_HOMOZYGOTES:" $N_HOMOZYGOTES

    # total number of variants
    TOTAL_V="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | cut -f1 -d' '  | paste -sd+ | bc)"
    echo "TOTAL_Variats:" $TOTAL_V

    # Proportion homozygotes
    aux_100="100"
    PROP_HOMOZYGOTES="$(awk '{print $1*$2/$3}' <<<"$aux_100 $N_HOMOZYGOTES $TOTAL_V")"
    echo "PROP_HOMOZYGOTES:" $PROP_HOMOZYGOTES

    # proportion heterozygotes
    PROP_HETEROZYGOTES="$(awk '{print $1-$2}' <<<"$aux_100 $PROP_HOMOZYGOTES")"
    echo "PROP_HETEROZYGOTES:" $PROP_HETEROZYGOTES
	
    #### Proportion Missing 
    NSITES="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | wc -l)"
    echo "Total number of sites:" $NSITES
    NMISSING="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | grep -E "([.]/[.]/[.]/[.])" | wc -l)"
    echo "Total number of missing sites:" $NMISSING
    PROP_MISSING="$(awk '{print $1*$2/$3}' <<<"$aux_100 $NMISSING $NSITES")"
    echo "PROP_MISSING:" $PROP_MISSING
	NPASS="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | cut -f7 | grep PASS | wc -l)"
	NFAIL="$(awk '{print $1-$2}' <<<"$NSITES $NPASS")"
	PROP_FAIL="$(awk '{print $1*$2/$3}' <<<"$aux_100 $NFAIL $NSITES")"
	echo "PROP_FAIL:" $PROP_FAIL 		# includes missing as well




   
fi







if [[ $SPLOIDY = "3" ]] ; then
	
	### triploid


    # Collect stats for all variants
    cat $SNIC_TMP/${SNAME}__aux_pass.1.txt | grep -oE "([0-4]/[0-4]/[0-4])"| sort | uniq -c > $SNIC_TMP/${outFile_root}_RAW.txt
	
    # remove spaces beggining of each line
    sed -i 's/^ *//' $SNIC_TMP/${outFile_root}_RAW.txt

    # remove invariant (0/0/0/0)
    cat $SNIC_TMP/${outFile_root}_RAW.txt | grep -v "0/0/0" > $SNIC_TMP/${SNAME}__aux_RAW2.txt

    # homozygotes, individual variants
    aux_1="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '1/1/1' | wc -l)"
    if [ -z "$aux_1" ] ; then							# checks whether variable is empty
         var_11="0"									# if empty
    else
         var_11="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '1/1/1' | cut -f1 -d' ')"	# if not empty
    fi

    echo "var_1111" $var_11

    aux_2="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '2/2/2' | wc -l)"
    if [ -z "$aux_2" ] ; then
         var_22="0"
    else
         var_22="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '2/2/2' | cut -f1 -d' ')"
    fi

    echo "var_2222" $var_22

    aux_3="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '3/3/3' | wc -l)"
    if [ -z "$aux_3" ] ; then
         var_33="0"
    else
         var_33="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '3/3/3' | cut -f1 -d' ')"
    fi

    echo "var_3333" $var_33

    aux_4="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '4/4/4' | wc -l)"
    if [ -z "$aux_4" ] ; then
         var_44="0"
    else
         var_44="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '4/4/4' | cut -f1 -d' ')"
    fi

    echo "var_4444" $var_44

    # Number of homozygotes, total
    N_HOMOZYGOTES="$(awk '{print $1+$2+$3+$4}' <<<"$var_11 $var_22 $var_33 $var_44")"
    echo "N_HOMOZYGOTES:" $N_HOMOZYGOTES

    # total number of variants
    TOTAL_V="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | cut -f1 -d' '  | paste -sd+ | bc)"
    echo "TOTAL_Variats:" $TOTAL_V

    # Proportion homozygotes
    aux_100="100"
    PROP_HOMOZYGOTES="$(awk '{print $1*$2/$3}' <<<"$aux_100 $N_HOMOZYGOTES $TOTAL_V")"
    echo "PROP_HOMOZYGOTES:" $PROP_HOMOZYGOTES

    # proportion heterozygotes
    PROP_HETEROZYGOTES="$(awk '{print $1-$2}' <<<"$aux_100 $PROP_HOMOZYGOTES")"
    echo "PROP_HETEROZYGOTES:" $PROP_HETEROZYGOTES
	
    #### Proportion Missing 
    NSITES="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | wc -l)"
    echo "Total number of sites:" $NSITES
    NMISSING="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | grep -E "([.]/[.]/[.])" | wc -l)"
    echo "Total number of missing sites:" $NMISSING
    PROP_MISSING="$(awk '{print $1*$2/$3}' <<<"$aux_100 $NMISSING $NSITES")"
    echo "PROP_MISSING:" $PROP_MISSING
	NPASS="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | cut -f7 | grep PASS | wc -l)"
	NFAIL="$(awk '{print $1-$2}' <<<"$NSITES $NPASS")"
	PROP_FAIL="$(awk '{print $1*$2/$3}' <<<"$aux_100 $NFAIL $NSITES")"
	echo "PROP_FAIL:" $PROP_FAIL 		# includes missing as well




   
fi




if [[ $SPLOIDY = "6" ]] ; then
	
	### tetraploid


    # Collect stats for all variants
    cat $SNIC_TMP/${SNAME}__aux_pass.1.txt | grep -oE "([0-4]/[0-4]/[0-4]/[0-4]/[0-4]/[0-4])"| sort | uniq -c > $SNIC_TMP/${outFile_root}_RAW.txt
	
    # remove spaces beggining of each line
    sed -i 's/^ *//' $SNIC_TMP/${outFile_root}_RAW.txt

    # remove invariant (0/0/0/0)
    cat $SNIC_TMP/${outFile_root}_RAW.txt | grep -v "0/0/0/0/0/0" > $SNIC_TMP/${SNAME}__aux_RAW2.txt

    # homozygotes, individual variants
    aux_1="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '1/1/1/1/1/1' | wc -l)"
    if [ -z "$aux_1" ] ; then							# checks whether variable is empty
         var_11="0"									# if empty
    else
         var_11="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '1/1/1/1/1/1' | cut -f1 -d' ')"	# if not empty
    fi

    echo "var_1111" $var_11

    aux_2="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '2/2/2/2/2/2' | wc -l)"
    if [ -z "$aux_2" ] ; then
         var_22="0"
    else
         var_22="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '2/2/2/2/2/2' | cut -f1 -d' ')"
    fi

    echo "var_2222" $var_22

    aux_3="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '3/3/3/3/3/3' | wc -l)"
    if [ -z "$aux_3" ] ; then
         var_33="0"
    else
         var_33="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '3/3/3/3/3/3' | cut -f1 -d' ')"
    fi

    echo "var_3333" $var_33

    aux_4="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '4/4/4/4/4/4' | wc -l)"
    if [ -z "$aux_4" ] ; then
         var_44="0"
    else
         var_44="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '4/4/4/4/4/4' | cut -f1 -d' ')"
    fi

    echo "var_4444" $var_44
	
    aux_5="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '5/5/5/5/5/5' | wc -l)"
    if [ -z "$aux_5" ] ; then
         var_55="0"
    else
         var_55="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '5/5/5/5/5/5' | cut -f1 -d' ')"
    fi

    echo "var_5555" $var_55
	
    aux_6="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '6/6/6/6/6/6' | wc -l)"
    if [ -z "$aux_6" ] ; then
         var_66="0"
    else
         var_66="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '6/6/6/6/6/6' | cut -f1 -d' ')"
    fi

    echo "var_6666" $var_66

    # Number of homozygotes, total
    N_HOMOZYGOTES="$(awk '{print $1+$2+$3+$4+$5+$6}' <<<"$var_11 $var_22 $var_33 $var_44 $var_55 $var_66")"
    echo "N_HOMOZYGOTES:" $N_HOMOZYGOTES

    # total number of variants
    TOTAL_V="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | cut -f1 -d' '  | paste -sd+ | bc)"
    echo "TOTAL_Variats:" $TOTAL_V

    # Proportion homozygotes
    aux_100="100"
    PROP_HOMOZYGOTES="$(awk '{print $1*$2/$3}' <<<"$aux_100 $N_HOMOZYGOTES $TOTAL_V")"
    echo "PROP_HOMOZYGOTES:" $PROP_HOMOZYGOTES

    # proportion heterozygotes
    PROP_HETEROZYGOTES="$(awk '{print $1-$2}' <<<"$aux_100 $PROP_HOMOZYGOTES")"
    echo "PROP_HETEROZYGOTES:" $PROP_HETEROZYGOTES
	
    #### Proportion Missing 
    NSITES="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | wc -l)"
    echo "Total number of sites:" $NSITES
    NMISSING="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | grep -E "([.]/[.]/[.]/[.]/[.]/[.])" | wc -l)"
    echo "Total number of missing sites:" $NMISSING
    PROP_MISSING="$(awk '{print $1*$2/$3}' <<<"$aux_100 $NMISSING $NSITES")"
    echo "PROP_MISSING:" $PROP_MISSING
	NPASS="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | cut -f7 | grep PASS | wc -l)"
	NFAIL="$(awk '{print $1-$2}' <<<"$NSITES $NPASS")"
	PROP_FAIL="$(awk '{print $1*$2/$3}' <<<"$aux_100 $NFAIL $NSITES")"
	echo "PROP_FAIL:" $PROP_FAIL 		# includes missing as well




   
fi






if [[ $SPLOIDY = "8" ]] ; then
	
	### tetraploid


    # Collect stats for all variants
    cat $SNIC_TMP/${SNAME}__aux_pass.1.txt | grep -oE "([0-4]/[0-4]/[0-4]/[0-4]/[0-4]/[0-4]/[0-4]/[0-4])"| sort | uniq -c > $SNIC_TMP/${outFile_root}_RAW.txt
	
    # remove spaces beggining of each line
    sed -i 's/^ *//' $SNIC_TMP/${outFile_root}_RAW.txt

    # remove invariant (0/0/0/0/0/0/0/0)
    cat $SNIC_TMP/${outFile_root}_RAW.txt | grep -v "0/0/0/0/0/0/0/0" > $SNIC_TMP/${SNAME}__aux_RAW2.txt

    # homozygotes, individual variants
    aux_1="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '1/1/1/1/1/1/1/1' | wc -l)"
    if [ -z "$aux_1" ] ; then							# checks whether variable is empty
         var_11="0"									# if empty
    else
         var_11="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '1/1/1/1/1/1/1/1' | cut -f1 -d' ')"	# if not empty
    fi

    echo "var_1111" $var_11

    aux_2="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '2/2/2/2/2/2/2/2' | wc -l)"
    if [ -z "$aux_2" ] ; then
         var_22="0"
    else
         var_22="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '2/2/2/2/2/2/2/2' | cut -f1 -d' ')"
    fi

    echo "var_2222" $var_22

    aux_3="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '3/3/3/3/3/3/3/3' | wc -l)"
    if [ -z "$aux_3" ] ; then
         var_33="0"
    else
         var_33="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '3/3/3/3/3/3/3/3' | cut -f1 -d' ')"
    fi

    echo "var_3333" $var_33

    aux_4="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '4/4/4/4/4/4/4/4' | wc -l)"
    if [ -z "$aux_4" ] ; then
         var_44="0"
    else
         var_44="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '4/4/4/4/4/4/4/4' | cut -f1 -d' ')"
    fi

    echo "var_4444" $var_44
	
    aux_5="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '5/5/5/5/5/5/5/5' | wc -l)"
    if [ -z "$aux_5" ] ; then
         var_55="0"
    else
         var_55="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '5/5/5/5/5/5/5/5' | cut -f1 -d' ')"
    fi

    echo "var_5555" $var_55
	
    aux_6="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '6/6/6/6/6/6/6/6' | wc -l)"
    if [ -z "$aux_6" ] ; then
         var_66="0"
    else
         var_66="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | grep '6/6/6/6/6/6/6/6' | cut -f1 -d' ')"
    fi

    echo "var_6666" $var_66

    # Number of homozygotes, total
    N_HOMOZYGOTES="$(awk '{print $1+$2+$3+$4+$5+$6}' <<<"$var_11 $var_22 $var_33 $var_44 $var_55 $var_66")"
    echo "N_HOMOZYGOTES:" $N_HOMOZYGOTES

    # total number of variants
    TOTAL_V="$(cat $SNIC_TMP/${SNAME}__aux_RAW2.txt | cut -f1 -d' '  | paste -sd+ | bc)"
    echo "TOTAL_Variats:" $TOTAL_V

    # Proportion homozygotes
    aux_100="100"
    PROP_HOMOZYGOTES="$(awk '{print $1*$2/$3}' <<<"$aux_100 $N_HOMOZYGOTES $TOTAL_V")"
    echo "PROP_HOMOZYGOTES:" $PROP_HOMOZYGOTES

    # proportion heterozygotes
    PROP_HETEROZYGOTES="$(awk '{print $1-$2}' <<<"$aux_100 $PROP_HOMOZYGOTES")"
    echo "PROP_HETEROZYGOTES:" $PROP_HETEROZYGOTES
	
    #### Proportion Missing 
    NSITES="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | wc -l)"
    echo "Total number of sites:" $NSITES
    NMISSING="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | grep -E "([.]/[.]/[.]/[.]/[.]/[.]/[.]/[.])" | wc -l)"
    echo "Total number of missing sites:" $NMISSING
    PROP_MISSING="$(awk '{print $1*$2/$3}' <<<"$aux_100 $NMISSING $NSITES")"
    echo "PROP_MISSING:" $PROP_MISSING
	NPASS="$(zcat $GO_AA/${GO_VCF[1]} | grep -v '^#' | cut -f7 | grep PASS | wc -l)"
	NFAIL="$(awk '{print $1-$2}' <<<"$NSITES $NPASS")"
	PROP_FAIL="$(awk '{print $1*$2/$3}' <<<"$aux_100 $NFAIL $NSITES")"
	echo "PROP_FAIL:" $PROP_FAIL 		# includes missing as well




   
fi









## Save results to file
echo  "Total_number_of_snps" "Total_number_of_indels" "Proportion_heterozygotes" "proportion_homozygotes" "proportion_missing" "proportion_fail" "average_read_depth_ALLsites" "average_read_depth_PASSsites" > $RR/${outFile_root}.txt
echo $NVAR_SNP $NVAR_INDELS $PROP_HETEROZYGOTES $PROP_HOMOZYGOTES $PROP_MISSING $PROP_FAIL $RD_avg_AllSites $RD_avg_PASS >> $RR/${outFile_root}.txt
