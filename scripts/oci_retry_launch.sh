#!/usr/bin/env bash
# keep trying to create the Always Free A1 instance in every availability domain until one has capacity
# run in Oracle Cloud Shell: bash oci_retry_launch.sh   (settings below can be overridden as environment variables)
set -uo pipefail

COMPARTMENT="${COMPARTMENT:-${OCI_TENANCY:-}}"       # root compartment = tenancy OCID
SUBNET_NAME="${SUBNET_NAME:-public subnet-hoofbeats-vcn}"
KEY_FILE="${KEY_FILE:-$HOME/hoofbeats.pub}"
NAME="${NAME:-hoofbeats}"
OCPUS="${OCPUS:-1}"
MEMORY_GB="${MEMORY_GB:-6}"
WAIT="${WAIT:-60}"                                  # seconds between rounds

die() { echo "error: $*" >&2; exit 1; }
[ -n "$COMPARTMENT" ] || die "set COMPARTMENT to your tenancy OCID (Profile menu > Tenancy > OCID)"
[ -s "$KEY_FILE" ] || die "put your SSH public key in $KEY_FILE (the one line from cat ~/.ssh/oracle_hoofbeats.pub)"

existing=$(oci compute instance list --compartment-id "$COMPARTMENT" --display-name "$NAME" \
  --lifecycle-state RUNNING --query 'data[0].id' --raw-output 2>/dev/null)
[ -z "$existing" ] || [ "$existing" = "null" ] || die "an instance named $NAME is already running"

SUBNET=$(oci network subnet list --compartment-id "$COMPARTMENT" --all \
  --query "data[?\"display-name\"=='$SUBNET_NAME'].id | [0]" --raw-output)
[ -n "$SUBNET" ] && [ "$SUBNET" != "null" ] || die "no subnet named '$SUBNET_NAME' in this compartment"

IMAGE=$(oci compute image list --compartment-id "$COMPARTMENT" --operating-system "Canonical Ubuntu" \
  --operating-system-version "24.04" --shape VM.Standard.A1.Flex --sort-by TIMECREATED --sort-order DESC \
  --query 'data[0].id' --raw-output)
[ -n "$IMAGE" ] && [ "$IMAGE" != "null" ] || die "no Ubuntu 24.04 image for A1 found"

read -r -a ADS <<< "$(oci iam availability-domain list --compartment-id "$COMPARTMENT" \
  --query "join(' ', data[].name)" --raw-output)"
[ "${#ADS[@]}" -gt 0 ] || die "could not list availability domains"

echo "subnet: $SUBNET"
echo "image:  $IMAGE"
echo "trying ${ADS[*]} every ${WAIT}s with $OCPUS OCPU / ${MEMORY_GB} GB. Stop with Ctrl+C."

round=0
while true; do
  round=$((round + 1))
  for ad in "${ADS[@]}"; do
    out=$(oci compute instance launch --availability-domain "$ad" --compartment-id "$COMPARTMENT" \
      --shape VM.Standard.A1.Flex --shape-config "{\"ocpus\": $OCPUS, \"memoryInGBs\": $MEMORY_GB}" \
      --subnet-id "$SUBNET" --image-id "$IMAGE" --assign-public-ip true --display-name "$NAME" \
      --ssh-authorized-keys-file "$KEY_FILE" --wait-for-state RUNNING 2>&1)
    if [ $? -eq 0 ]; then
      echo "$(date +%H:%M:%S) created in $ad"
      id=$(echo "$out" | grep -o '"id": "ocid1.instance[^"]*' | head -1 | cut -d'"' -f4)
      ip=$(oci compute instance list-vnics --instance-id "$id" --query 'data[0]."public-ip"' --raw-output 2>/dev/null)
      echo "public IP: ${ip:-see the instance page}"
      exit 0
    elif echo "$out" | grep -qi "capacity"; then
      echo "$(date +%H:%M:%S) round $round, $ad: out of capacity"
    elif echo "$out" | grep -qi "TooManyRequests"; then
      echo "$(date +%H:%M:%S) rate limited, waiting longer"; sleep "$WAIT"
    elif echo "$out" | grep -qi "LimitExceeded"; then
      die "over the Always Free limit: lower OCPUS/MEMORY_GB or delete another A1 instance"
    else
      echo "$out" | tail -20; die "unexpected error (above), stopping"
    fi
  done
  sleep "$WAIT"
done
