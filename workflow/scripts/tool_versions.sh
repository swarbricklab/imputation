#!/usr/bin/env bash
# Run in the same environment as the corresponding workflow rules.
set -eu
for tool in "$@"; do
    case "$tool" in
        plink | plink2) cmd=("$tool" --version); pattern='^PLINK v([^ ]+).*' ;;
        bcftools) cmd=(bcftools --version); pattern='^bcftools ([^ ]+).*' ;;
        bgzip) cmd=(bgzip --version); pattern='^bgzip \(htslib\) ([^ ]+).*' ;;
        Rscript) cmd=(Rscript --version); pattern='^Rscript .*version ([^ ]+).*' ;;
        vcftools) cmd=(vcftools --version); pattern='^VCFtools \(([^)]+)\).*' ;;
        CrossMap) cmd=(CrossMap.py --version); pattern='^CrossMap ([^ ]+).*' ;;
        eagle) cmd=(eagle --help); pattern='^.*Eagle v([[:alnum:].+-]+).*' ;;
        minimac4) cmd=(minimac4 --noPhoneHome --help); pattern='^[[:space:]]*Version: ([[:alnum:].+-]+).*' ;;
        java) cmd=(java -version); pattern='^.*version "([^"]+)".*' ;;
        GenotypeHarmonizer)
            cmd=(java -jar /opt/GenotypeHarmonizer-1.4.23/GenotypeHarmonizer.jar --help)
            pattern='^.*--- Version: ([^ ]+) ---.*' ;;
        *) echo "Unknown version probe: $tool" >&2; exit 1 ;;
    esac
    # Some older programs print their banner and return a usage error for help.
    banner=$("${cmd[@]}" 2>&1) || :
    version=$(sed -nE "s/$pattern/\\1/p" <<<"$banner")
    if [[ -z "$version" || "$version" == *$'\n'* ]]; then
        echo "Could not identify $tool from its version banner: ${banner:0:600}" >&2
        exit 1
    fi
    printf '%s\t%s\n' "$tool" "$version"
done
